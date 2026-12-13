"""
Experimento de Física Experimental — Pêndulo Simples

Processa medições de tempo para N comprimentos de fio (L), calcula médias,
incertezas estatísticas do período (T) e de T², ajusta a reta T² = a·L + b
pelo Método dos Mínimos Quadrados (MMQ), determina a aceleração da gravidade (g)
com propagação de incertezas e gera os gráficos de análise.
"""

import argparse
import json
import math
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

DIRETORIO_PROJETO = Path(__file__).resolve().parent
CAMINHO_DADOS_PADRAO = DIRETORIO_PROJETO / "dados" / "dados_pendulo.json"
PASTA_OUTPUT_PADRAO = DIRETORIO_PROJETO / "output"


def carregar_dados_pendulo(caminho_json: Path | str) -> dict:
    """Lê o arquivo JSON com os parâmetros e medições do experimento."""
    with open(caminho_json, "r", encoding="utf-8") as arquivo:
        return json.load(arquivo)


def calcular_estatisticas_periodos(
    medicoes: list[dict], num_oscilacoes: int
) -> dict[str, np.ndarray]:
    """
    Calcula comprimento em metros, período médio T, T² e respectivas incertezas
    estatísticas (erro padrão da média e propagação para T²), ordenados por L.
    """
    comprimentos_m: list[float] = []
    periodos_s: list[float] = []
    incertezas_periodo_s: list[float] = []
    periodos_quad_s2: list[float] = []
    incertezas_periodo_quad_s2: list[float] = []

    for ponto in medicoes:
        comprimento_m = float(ponto["L_cm"]) / 100.0
        tempos_s = np.array(ponto["t"], dtype=float)

        tempo_medio_s = float(np.mean(tempos_s))
        desvio_amostral_t = (
            float(np.std(tempos_s, ddof=1)) if len(tempos_s) > 1 else 0.0
        )
        erro_padrao_t = desvio_amostral_t / math.sqrt(len(tempos_s))

        periodo_medio_s = tempo_medio_s / num_oscilacoes
        incerteza_t = erro_padrao_t / num_oscilacoes

        periodo_quad_s2 = periodo_medio_s**2
        # Propagação de incerteza para T²: sigma(T²) = 2 · T · sigma(T)
        incerteza_t2 = 2.0 * periodo_medio_s * incerteza_t

        comprimentos_m.append(comprimento_m)
        periodos_s.append(periodo_medio_s)
        incertezas_periodo_s.append(incerteza_t)
        periodos_quad_s2.append(periodo_quad_s2)
        incertezas_periodo_quad_s2.append(incerteza_t2)

    vetor_l = np.array(comprimentos_m)
    vetor_t = np.array(periodos_s)
    vetor_sigma_t = np.array(incertezas_periodo_s)
    vetor_t2 = np.array(periodos_quad_s2)
    vetor_sigma_t2 = np.array(incertezas_periodo_quad_s2)

    # Ordena por comprimento L para facilitar visualização nos gráficos
    ordem = np.argsort(vetor_l)
    return {
        "L": vetor_l[ordem],
        "T": vetor_t[ordem],
        "sigma_T": vetor_sigma_t[ordem],
        "T2": vetor_t2[ordem],
        "sigma_T2": vetor_sigma_t2[ordem],
    }


def executar_regressao_mmq(x: np.ndarray, y: np.ndarray) -> dict[str, float]:
    """
    Ajusta y = a·x + b pelo Método dos Mínimos Quadrados (MMQ) analítico.
    Retorna somatórios, coeficientes e incertezas analíticas.
    """
    num_pontos = len(x)
    if num_pontos < 3:
        raise ValueError(
            "São necessários pelo menos 3 pontos para estimar a incerteza dos parâmetros (N - 2)."
        )

    soma_x = float(np.sum(x))
    soma_x2 = float(np.sum(x**2))
    soma_y = float(np.sum(y))
    soma_xy = float(np.sum(x * y))

    delta = num_pontos * soma_x2 - soma_x**2
    coef_angular = (num_pontos * soma_xy - soma_x * soma_y) / delta
    coef_linear = (soma_y * soma_x2 - soma_x * soma_xy) / delta

    residuos = y - (coef_angular * x + coef_linear)
    desvio_residual_y = float(np.sqrt(np.sum(residuos**2) / (num_pontos - 2)))
    sigma_angular = desvio_residual_y * float(np.sqrt(num_pontos / delta))
    sigma_linear = desvio_residual_y * float(np.sqrt(soma_x2 / delta))

    return {
        "N": num_pontos,
        "delta": delta,
        "sum_L": soma_x,
        "sum_L2": soma_x2,
        "sum_T2": soma_y,
        "sum_L_T2": soma_xy,
        "coef_angular": coef_angular,
        "sigma_angular": sigma_angular,
        "coef_linear": coef_linear,
        "sigma_linear": sigma_linear,
        "s_y": desvio_residual_y,
    }


def calcular_gravidade(
    coef_angular: float, sigma_angular: float, g_esperado: dict[str, float]
) -> dict[str, float]:
    """
    Determina g a partir de T² = (4π²/g)·L => a = 4π²/g => g = 4π²/a,
    com propagação de incerteza e comparação com o valor de referência.
    """
    quatro_pi2 = 4.0 * (math.pi**2)
    g_calculado = quatro_pi2 / coef_angular
    sigma_g = (quatro_pi2 / (coef_angular**2)) * sigma_angular

    valor_esperado = float(g_esperado["valor"])
    incerteza_esperada = float(g_esperado["incerteza"])
    discrepancia = abs(g_calculado - valor_esperado)
    sigma_combinada = math.sqrt(sigma_g**2 + incerteza_esperada**2)

    return {
        "g_calculado": g_calculado,
        "sigma_g": sigma_g,
        "g_esperado": valor_esperado,
        "sigma_g_esperado": incerteza_esperada,
        "discrepancia": discrepancia,
        "sigma_combinada": sigma_combinada,
    }


def gerar_graficos(
    dados_proc: dict[str, np.ndarray],
    regressao: dict[str, float],
    g_calculado: float,
    pasta_saida: Path,
) -> tuple[Path, Path]:
    """Gera e salva os gráficos T vs L e T² vs L em alta resolução."""
    pasta_saida.mkdir(parents=True, exist_ok=True)

    comprimentos = dados_proc["L"]
    periodos = dados_proc["T"]
    sigma_t = dados_proc["sigma_T"]
    periodos_quad = dados_proc["T2"]
    sigma_t2 = dados_proc["sigma_T2"]

    coef_a = regressao["coef_angular"]
    coef_b = regressao["coef_linear"]
    l_ajuste = np.linspace(float(np.min(comprimentos)) * 0.9, float(np.max(comprimentos)) * 1.05, 200)

    # Gráfico 1: T vs L
    caminho_g1 = pasta_saida / "grafico1_T_vs_L.png"
    plt.figure(figsize=(7, 5))
    plt.errorbar(
        comprimentos, periodos, yerr=sigma_t, fmt="o",
        color="darkblue", ecolor="gray", capsize=3, label="Dados experimentais",
    )
    plt.plot(
        l_ajuste, 2 * math.pi * np.sqrt(l_ajuste / g_calculado), "--",
        color="darkorange", label=r"Ajuste $T = 2\pi\sqrt{L/g}$",
    )
    plt.title("Gráfico 1: Período $T$ em função do comprimento $L$")
    plt.xlabel("Comprimento $L$ (m)")
    plt.ylabel("Período $T$ (s)")
    plt.grid(True, linestyle=":", alpha=0.6)
    plt.legend()
    plt.tight_layout()
    plt.savefig(caminho_g1, dpi=300)
    plt.close()

    # Gráfico 2: T² vs L (linearizado)
    caminho_g2 = pasta_saida / "grafico2_T2_vs_L.png"
    plt.figure(figsize=(7, 5))
    plt.errorbar(
        comprimentos, periodos_quad, yerr=sigma_t2, fmt="s",
        color="crimson", ecolor="gray", capsize=3, label="Dados experimentais",
    )
    plt.plot(
        l_ajuste, coef_a * l_ajuste + coef_b, "-",
        color="navy", label=f"Ajuste linear: $T^2 = {coef_a:.3f}L {coef_b:+.3f}$",
    )
    plt.title("Gráfico 2: $T^2$ em função do comprimento $L$ (Linearizado)")
    plt.xlabel("Comprimento $L$ (m)")
    plt.ylabel(r"$T^2$ ($s^2$)")
    plt.grid(True, linestyle=":", alpha=0.6)
    plt.legend()
    plt.tight_layout()
    plt.savefig(caminho_g2, dpi=300)
    plt.close()

    return caminho_g1, caminho_g2


def processar_experimento(
    caminho_json: Path | str = CAMINHO_DADOS_PADRAO,
    pasta_resultados: Path | str = PASTA_OUTPUT_PADRAO,
) -> dict[str, float]:
    """Executa o pipeline completo de análise do pêndulo simples."""
    config = carregar_dados_pendulo(caminho_json)
    num_oscilacoes = int(config.get("n_oscilacoes", 10))
    g_esperado = config.get("g_esperado", {"valor": 9.78, "incerteza": 0.01})

    dados_proc = calcular_estatisticas_periodos(config["dados"], num_oscilacoes)
    regressao = executar_regressao_mmq(dados_proc["L"], dados_proc["T2"])
    resultado_g = calcular_gravidade(
        regressao["coef_angular"], regressao["sigma_angular"], g_esperado
    )

    pasta_saida = Path(pasta_resultados)
    gerar_graficos(dados_proc, regressao, resultado_g["g_calculado"], pasta_saida)

    resumo = {**regressao, **resultado_g}
    caminho_resumo = pasta_saida / "resultados_calculados.json"
    with open(caminho_resumo, "w", encoding="utf-8") as arquivo:
        json.dump(resumo, arquivo, indent=2, ensure_ascii=False)

    return resumo


def exibir_resumo(resumo: dict[str, float]) -> None:
    """Imprime um resumo formatado dos resultados experimentais no terminal."""
    print("=" * 64)
    print("  ANÁLISE DO EXPERIMENTO DE PÊNDULO SIMPLES (MMQ)")
    print("=" * 64)
    print(f"Pontos analisados (N) : {resumo['N']}")
    print(
        f"Coef. angular (a)     : ({resumo['coef_angular']:.4f} +/- {resumo['sigma_angular']:.4f}) s^2/m"
    )
    print(
        f"Coef. linear (b)      : ({resumo['coef_linear']:.4f} +/- {resumo['sigma_linear']:.4f}) s^2"
    )
    print(
        f"Gravidade calculada   : ({resumo['g_calculado']:.2f} +/- {resumo['sigma_g']:.2f}) m/s^2"
    )
    print(
        f"Gravidade esperada    : ({resumo['g_esperado']:.2f} +/- {resumo['sigma_g_esperado']:.2f}) m/s^2"
    )
    print(
        f"Discrepância          : {resumo['discrepancia']:.3f} m/s^2 "
        f"(sigma combinada = {resumo['sigma_combinada']:.3f} m/s^2)"
    )
    print("=" * 64)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Analisa medições do experimento de Pêndulo Simples (MMQ e cálculo de g)."
    )
    parser.add_argument(
        "--entrada",
        type=Path,
        default=CAMINHO_DADOS_PADRAO,
        help="Caminho do JSON com os dados do experimento (padrão: dados/dados_pendulo.json).",
    )
    parser.add_argument(
        "--saida",
        type=Path,
        default=PASTA_OUTPUT_PADRAO,
        help="Pasta de saída para gráficos e resultados_calculados.json (padrão: output/).",
    )
    args = parser.parse_args()

    resumo_final = processar_experimento(
        caminho_json=args.entrada, pasta_resultados=args.saida
    )
    exibir_resumo(resumo_final)
