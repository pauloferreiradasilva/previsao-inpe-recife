# previsao-inpe-recife

Chuva prevista para o Recife pelos modelos WRF 7 km e MONAN 10 km do INPE/CPTEC, lida dos arquivos abertos do instituto.

O GitHub Actions roda `coletor_inpe.py` quatro vezes por dia e atualiza `previsao_inpe.json`:
https://raw.githubusercontent.com/pauloferreiradasilva/previsao-inpe-recife/main/previsao_inpe.json

O arquivo traz, para quatro pontos da cidade, a chuva de cada hora em vários cenários. Os cenários são as células do modelo num raio de 12 km, nas últimas rodadas, sem calibração. Não é um alerta.

Para rodar à mão: `pip install -r requirements.txt` e `python coletor_inpe.py`.

O GitHub pode pausar a agenda se o repositório ficar 60 dias sem atividade. Para reativar, abra a aba Actions.

Fonte dos dados: Instituto Nacional de Pesquisas Espaciais (INPE), CPTEC.
