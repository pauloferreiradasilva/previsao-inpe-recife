"""Coletor da previsão de chuva do INPE para o Recife.

Lê a chuva prevista pelos dois modelos do INPE/CPTEC, em arquivos abertos e sem senha, recorta o Recife e grava
um JSON pequeno no formato sgrd-previsao/1:
  - WRF 7 km, de hora em hora, uma rodada por dia;
  - MONAN 10 km, de 3 em 3 horas, duas rodadas por dia. Os arquivos têm 5 GB: só as linhas do Recife são baixadas.

    python coletor_inpe.py --saida previsao_inpe.json

Cenários: cada rodada é uma previsão única. Para estimar a incerteza, cada ponto usa as células do modelo num
raio de 12 km (erro de posição da chuva) nas últimas rodadas (erro de evolução).

Requer Python 3.10+, numpy, rasterio e h5py.
"""
from __future__ import annotations

import argparse
import io
import json
import math
import re
import sys
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timedelta, timezone
from pathlib import Path

import numpy as np

BASE = "https://ftp.cptec.inpe.br/modelos/tempo/WRF/ams_07km/recortes/prec"
FORMATO = "sgrd-previsao/1"
PRAZO_MAX_H = 180
RAIO_KM = 12.0
# Pontos de referência no Recife
PONTOS = [
    {"nome": "Recife – centro", "lat": -8.0476, "lon": -34.8770},
    {"nome": "Recife – zona norte (morros)", "lat": -8.0040, "lon": -34.9200},
    {"nome": "Recife – zona oeste", "lat": -8.0400, "lon": -34.9600},
    {"nome": "Recife – zona sul (Ibura)", "lat": -8.1180, "lon": -34.9400},
]


class SemPrevisao(RuntimeError):
    """O INPE não tem rodada recente completa."""


def endereco(rodada: datetime, hora: int) -> str:
    alvo = rodada + timedelta(hours=hora)
    return f"{BASE}/{rodada:%Y/%m/%d/%H}/WRF_cpt_07KM_{rodada:%Y%m%d%H}_{alvo:%Y%m%d%H}.grib2"


def _abrir(url: str, metodo: str = "GET", faixa: tuple[int, int] | None = None, tentativas: int = 3) -> bytes:
    for i in range(tentativas):
        try:
            cab = {"User-Agent": "coletor-previsao/1.0"}
            if faixa:
                cab["Range"] = f"bytes={faixa[0]}-{faixa[0] + faixa[1] - 1}"
            with urllib.request.urlopen(urllib.request.Request(url, method=metodo, headers=cab), timeout=60) as r:
                if faixa and r.status != 206:
                    raise ValueError("O servidor do INPE não aceitou baixar só um trecho do arquivo.")
                b = r.read()
            if faixa and len(b) != faixa[1]:
                raise ConnectionError("trecho incompleto")
            return b
        except urllib.error.HTTPError as e:
            if e.code == 404 or i == tentativas - 1:
                raise
        except (urllib.error.URLError, TimeoutError, ConnectionError):
            if i == tentativas - 1:
                raise
        time.sleep(2 * (i + 1))
    raise AssertionError("inalcançável")


def existe(url: str) -> bool:
    try:
        _abrir(url, "HEAD")
        return True
    except urllib.error.HTTPError as e:
        if e.code == 404:
            return False
        raise


def ler_acumulado(conteudo: bytes, rodada: datetime, hora: int, celulas: list[tuple[float, float]] | None, pontos, raio_km):
    """Lê a chuva acumulada desde o início da rodada. Na primeira chamada escolhe as células de cada ponto."""
    from rasterio.io import MemoryFile

    with MemoryFile(conteudo, ext=".grib2") as mem, mem.open() as d:
        t = d.tags(1)
        m = re.match(r"^\s*(\d+) hr Total precipitation", t.get("GRIB_COMMENT", ""))
        if not m or int(m.group(1)) != hora or int(t["GRIB_REF_TIME"].split()[0]) != int(rodada.timestamp()):
            raise ValueError(f"Arquivo do INPE com conteúdo inesperado na hora {hora}: {t.get('GRIB_COMMENT')}")
        if celulas is None:
            celulas = []
            for p in pontos:
                li, co = d.index(p["lon"], p["lat"])
                viz = []
                for i in range(li - 4, li + 5):
                    for j in range(co - 4, co + 5):
                        lon, lat = d.xy(i, j)
                        dx = (lon - p["lon"]) * 111.32 * math.cos(math.radians(p["lat"]))
                        dy = (lat - p["lat"]) * 110.57
                        if math.hypot(dx, dy) <= raio_km:
                            viz.append((i, j))
                celulas.append(viz)
        a = d.read(1, masked=True)
        valores = [np.array([float(a[i, j]) if a[i, j] is not np.ma.masked else math.nan for i, j in v]) for v in celulas]
    if any(np.isnan(v).any() or (v < 0).any() or (v > 5000).any() for v in valores):
        raise ValueError(f"Chuva inválida no arquivo do INPE, hora {hora}.")
    return celulas, valores


def coletar_wrf(agora: datetime | None = None, horas: int = 100, rodadas: int = 2, raio_km: float = RAIO_KM, pontos=None, conexoes: int = 6, avisar=lambda s: None) -> dict:
    """Devolve o pacote sgrd-previsao/1. A hora k de cada membro cobre [inicio + k, inicio + k + 1)."""
    pontos = pontos or PONTOS
    agora = (agora or datetime.now(timezone.utc)).astimezone(timezone.utc)
    inicio = agora.replace(minute=0, second=0, microsecond=0)
    hoje = agora.replace(hour=0, minute=0, second=0, microsecond=0)
    boas = []
    for k in range(rodadas + 2):
        r = hoje - timedelta(days=k)
        a = int((inicio - r).total_seconds() // 3600)
        if a + horas <= PRAZO_MAX_H and existe(endereco(r, a + horas)):
            boas.append((r, a))
        if len(boas) == rodadas:
            break
    if not boas:
        raise SemPrevisao("O INPE não tem rodada recente completa do WRF 7 km. Tente de novo mais tarde.")
    membros = [[] for _ in pontos]
    celulas = None
    for r, a in boas:
        avisar(f"WRF, rodada {r:%d/%m %HZ}: baixando {horas + 1} arquivos")
        lista = [h for h in range(a, a + horas + 1) if h > 0]
        # em lotes, para não guardar todos os arquivos na memória
        acum = {0: [0.0] * len(pontos)} if a == 0 else {}
        with ThreadPoolExecutor(conexoes) as ex:
            for i in range(0, len(lista), conexoes * 2):
                lote = lista[i:i + conexoes * 2]
                for h, b in zip(lote, ex.map(lambda h: _abrir(endereco(r, h)), lote)):
                    celulas, acum[h] = ler_acumulado(b, r, h, celulas, pontos, raio_km)
        for p in range(len(pontos)):
            serie = np.array([np.broadcast_to(acum[h][p], len(celulas[p])) for h in range(a, a + horas + 1)])
            # o arredondamento do GRIB pode fazer o acumulado recuar centésimos
            passo = np.diff(serie, axis=0)
            if passo.min() < -1.0:
                raise ValueError("Os arquivos do INPE não vieram acumulados desde o início da rodada.")
            membros[p] += [[round(float(v), 2) for v in col] for col in np.maximum(passo, 0).T]
    return _pacote("inpe_wrf7", "INPE/CPTEC · WRF 7 km", "passo de 1 h", [r for r, _ in boas], inicio, agora, raio_km, pontos, membros)


def _pacote(ident, nome, passo, rodadas, inicio, agora, raio_km, pontos, membros) -> dict:
    iso = lambda d: d.strftime("%Y-%m-%dT%H:%M:%SZ")
    return {
        "formato": FORMATO,
        "fonte": {
            "id": ident, "nome": nome,
            "atribuicao": "Instituto Nacional de Pesquisas Espaciais (INPE), CPTEC",
            "metodo": f"{len(rodadas)} rodada(s) × células num raio de {raio_km:g} km, {passo}; sem calibração",
        },
        "rodada_utc": iso(rodadas[0]), "rodadas_utc": [iso(r) for r in rodadas],
        "inicio_utc": iso(inicio), "gerado_em": iso(agora),
        "pontos": [{**p, "membros": m} for p, m in zip(pontos, membros)],
    }


# ---------------------------------------------------------------- MONAN 10 km
BASE_MONAN = "https://dataserver.cptec.inpe.br/dataserver_modelos/monan/10km/brutos"
CHUVA_MONAN = ("rainnc", "rainc")


def endereco_monan(rodada: datetime, hora: int) -> str:
    alvo = rodada + timedelta(hours=hora)
    return f"{BASE_MONAN}/{rodada:%Y/%m/%d/%H}/MONAN_DIAG_G_POS_GFS_{rodada:%Y%m%d%H}_{alvo:%Y%m%d%H}.00.00.x5898242L55.nc"


class _Remoto(io.RawIOBase):
    """Arquivo remoto lido por trechos: o h5py só busca os índices, não os 5 GB."""

    def __init__(self, url: str):
        with urllib.request.urlopen(urllib.request.Request(url, method="HEAD", headers={"User-Agent": "coletor-previsao/1.0"}), timeout=60) as r:
            self.tam = int(r.headers["Content-Length"])
        self.url, self.pos = url, 0

    def readable(self):
        return True

    def seekable(self):
        return True

    def tell(self):
        return self.pos

    def seek(self, d, de=0):
        self.pos = d + (0 if de == 0 else self.pos if de == 1 else self.tam)
        return self.pos

    def readinto(self, b):
        k = min(len(b), self.tam - self.pos)
        if k <= 0:
            return 0
        b[:k] = _abrir(self.url, faixa=(self.pos, k))
        self.pos += k
        return k


def mapa_monan(url: str, linhas: list[int], colunas: list[int]) -> dict:
    """Onde ficam, no arquivo, as linhas pedidas de cada variável de chuva: {variável: [(posição, bytes)]}.

    Os blocos não são comprimidos, então cada linha é um trecho contínuo que pode ser baixado sozinho."""
    import h5py

    with io.BufferedReader(_Remoto(url), 65536) as arq, h5py.File(arq, "r") as f:
        if abs(float(f["latitude"][0]) + 90) > 1e-3 or abs(float(f["longitude"][10]) - 1) > 1e-3:
            raise ValueError("A grade do MONAN mudou.")
        saida = {}
        for v in CHUVA_MONAN:
            d = f[v]
            if d.shape != (1, 1801, 3601) or d.dtype.str != "<f4" or not d.chunks or d.compression or d.shuffle or d.fletcher32:
                raise ValueError(f"A variável {v} do MONAN mudou de formato.")
            _, cl, cc = d.chunks
            if colunas[0] // cc != colunas[-1] // cc:
                raise ValueError("O recorte do Recife ficou dividido entre dois blocos do MONAN.")
            trechos = []
            for i in linhas:
                bl = d.id.get_chunk_info_by_coord((0, i // cl * cl, colunas[0] // cc * cc))
                if bl.byte_offset is None:
                    raise ValueError(f"Bloco de {v} ausente no arquivo do MONAN.")
                trechos.append((bl.byte_offset + ((i % cl) * cc + colunas[0] % cc) * 4, len(colunas) * 4))
            saida[v] = trechos
        return saida


def coletar_monan(agora: datetime | None = None, horas: int = 100, rodadas: int = 3, raio_km: float = RAIO_KM, pontos=None, conexoes: int = 6, avisar=lambda s: None) -> dict:
    """MONAN 10 km: grade global regular de 0,1°, chuva acumulada (rainnc + rainc) a cada 3 h, repartida por igual nas horas."""
    pontos = pontos or PONTOS
    agora = (agora or datetime.now(timezone.utc)).astimezone(timezone.utc)
    inicio = agora.replace(minute=0, second=0, microsecond=0)
    r = agora.replace(hour=agora.hour // 12 * 12, minute=0, second=0, microsecond=0)
    boas = []
    for _ in range(rodadas + 3):
        a = int((inicio - r).total_seconds() // 3600)
        fim = -(-(a + horas) // 3) * 3
        if fim <= 264 and existe(endereco_monan(r, fim)):
            boas.append((r, a, fim))
        if len(boas) == rodadas:
            break
        r -= timedelta(hours=12)
    if not boas:
        raise SemPrevisao("O INPE não tem rodada recente completa do MONAN 10 km.")
    celulas = []
    for p in pontos:
        li, co = round((p["lat"] + 90) * 10), round((p["lon"] % 360) * 10)
        celulas.append([(i, j) for i in range(li - 3, li + 4) for j in range(co - 3, co + 4)
                        if math.hypot((j / 10 - p["lon"] % 360) * 111.32 * math.cos(math.radians(p["lat"])), (i / 10 - 90 - p["lat"]) * 110.57) <= raio_km])
    linhas = list(range(min(i for c in celulas for i, _ in c), max(i for c in celulas for i, _ in c) + 1))
    colunas = list(range(min(j for c in celulas for _, j in c), max(j for c in celulas for _, j in c) + 1))
    membros = [[] for _ in pontos]
    for r, a, fim in boas:
        avisar(f"MONAN, rodada {r:%d/%m %HZ}: lendo {fim // 3 - a // 3 + 1} horários")
        passos = list(range(a // 3 * 3, fim + 1, 3))
        # a posição das variáveis é a mesma em todos os horários da rodada; confere no primeiro e no último
        mapa = mapa_monan(endereco_monan(r, passos[-1]), linhas, colunas)
        if mapa != mapa_monan(endereco_monan(r, max(3, passos[0])), linhas, colunas):
            raise ValueError("Os arquivos do MONAN têm estruturas diferentes na mesma rodada.")

        def ler(h):
            if h == 0:
                return np.zeros((len(linhas), len(colunas)))
            s = np.zeros((len(linhas), len(colunas)))
            for v in CHUVA_MONAN:
                ini, fim_t = mapa[v][0][0], sum(mapa[v][-1])
                bruto = _abrir(endereco_monan(r, h), faixa=(ini, fim_t - ini))
                s += np.array([np.frombuffer(bruto, "<f4", len(colunas), p - ini) for p, _ in mapa[v]], dtype=float)
            if not np.isfinite(s).all() or s.min() < -0.01 or s.max() > 5000:
                raise ValueError(f"Chuva inválida no MONAN, hora {h}.")
            return s

        with ThreadPoolExecutor(conexoes) as ex:
            campos = list(ex.map(ler, passos))
        for p, cs in enumerate(celulas):
            for i, j in cs:
                ac = np.interp(np.arange(a, a + horas + 1), passos, [c[i - linhas[0], j - colunas[0]] for c in campos])
                d = np.diff(ac)
                if d.min() < -1.0:
                    raise ValueError("Os arquivos do MONAN não vieram acumulados desde o início da rodada.")
                membros[p].append([round(float(v), 2) for v in np.maximum(d, 0)])
    return _pacote("inpe_monan10", "INPE · MONAN 10 km", "passo de 3 h", [r for r, _, _ in boas], inicio, agora, raio_km, pontos, membros)


def coletar(horas: int = 100, raio_km: float = RAIO_KM, pontos=None, avisar=lambda s: None) -> dict:
    """Junta os modelos do INPE. Se um falhar, segue com o outro e registra o motivo em "falhas"."""
    pacotes, falhas = [], []
    with ThreadPoolExecutor(2) as ex:  # servidores diferentes: um não atrasa o outro
        tarefas = [(n, ex.submit(f, horas=horas, raio_km=raio_km, pontos=pontos, avisar=avisar)) for n, f in (("WRF 7 km", coletar_wrf), ("MONAN 10 km", coletar_monan))]
        for nome, tarefa in tarefas:
            try:
                pacotes.append(tarefa.result())
            except (SemPrevisao, ValueError, KeyError, OSError) as e:
                falhas.append(f"{nome}: {e}")
                avisar(f"{nome} ficou de fora: {e}")
    if not pacotes:
        raise SemPrevisao("Nenhum modelo do INPE disponível. " + " ".join(falhas))
    return {"formato": FORMATO, "pacotes": pacotes, "falhas": falhas}


def main() -> int:
    ap = argparse.ArgumentParser(description="Chuva prevista pelos modelos do INPE para o Recife")
    ap.add_argument("--saida", default="previsao_inpe.json")
    ap.add_argument("--horas", type=int, default=100)
    ap.add_argument("--raio-km", type=float, default=RAIO_KM)
    a = ap.parse_args()
    try:
        j = coletar(horas=a.horas, raio_km=a.raio_km, avisar=print)
    except SemPrevisao as e:
        print(f"Falha: {e}", file=sys.stderr)
        return 1
    destino = Path(a.saida)
    tmp = destino.with_suffix(destino.suffix + ".tmp")
    tmp.write_text(json.dumps(j, ensure_ascii=False, separators=(",", ":")), encoding="utf-8")
    tmp.replace(destino)
    for p in j["pacotes"]:
        print(f"{destino}: {p['fonte']['nome']}, rodada {p['rodada_utc']}, {len(p['pontos'][0]['membros'])} cenários por ponto, {a.horas} h")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
