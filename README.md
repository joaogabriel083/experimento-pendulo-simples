# Experimento de Física Experimental — Pêndulo Simples

Script em Python para tratamento estatístico de dados do experimento de **Pêndulo Simples**, ajuste linear pelo **Método dos Mínimos Quadrados (MMQ)**, determinação experimental da aceleração da gravidade ($g$) com propagação de incertezas e geração automática de gráficos.

## Estrutura do Projeto

O projeto separa os **dados coletados**, o **script de análise** e os **outputs de exemplo** (gráficos e JSON calculado):

```text
02-experimento-pendulo-simples/
├── dados/
│   └── dados_pendulo.json           # [Entrada] Comprimentos L (cm) e tempos medidos
├── output/
│   ├── resultados_calculados.json   # [Saída de exemplo] Parâmetros do ajuste MMQ e valor de g
│   ├── grafico1_T_vs_L.png          # [Saída de exemplo] Período (T) vs Comprimento (L)
│   └── grafico2_T2_vs_L.png         # [Saída de exemplo] Linearizado T² vs L
├── analise_pendulo.py               # Script principal de análise
├── requirements.txt
└── README.md
```

## O que o script faz

1. Converte os comprimentos de centímetros para metros e calcula o período médio $T = \bar{t} / n_{\text{osc}}$ com erro padrão da média.
2. Lineariza a relação $T = 2\pi\sqrt{L/g}$ na forma $T^2 = a \cdot L + b$, propagando a incerteza $\sigma_{T^2} = 2T\sigma_T$.
3. Ajusta $a$ e $b$ via MMQ analítico e obtém $g = 4\pi^2 / a$ com respectiva incerteza $\sigma_g$.
4. Compara $g_{\text{calculado}}$ com $g_{\text{esperado}}$ usando discrepância e incerteza combinada.
5. Salva `resultados_calculados.json` e os dois gráficos `.png` na pasta `output/`.

## Como executar com os dados de exemplo

```bash
pip install -r requirements.txt
python analise_pendulo.py
```

## Como replicar com outro experimento

Basta criar um novo arquivo JSON seguindo a estrutura abaixo e passá-lo via `--entrada` (e opcionalmente definir outra pasta de saída com `--saida`):

```bash
python analise_pendulo.py --entrada caminho/meus_dados.json --saida minha_pasta_output
```

### Estrutura esperada do JSON de entrada

```json
{
  "n_oscilacoes": 10,
  "g_esperado": {
    "valor": 9.78,
    "incerteza": 0.01
  },
  "dados": [
    {
      "L_cm": 47.5,
      "t": [13.77, 13.57, 13.60, 13.40, 13.55]
    }
  ]
}
```

- `n_oscilacoes`: número de oscilações completas cronometradas em cada medição de `t`.
- `g_esperado`: valor de referência local para comparação.
- `dados`: lista com pelo menos 3 comprimentos `L_cm` (em centímetros) e a lista de tempos `t` (em segundos) para cada repetição.
