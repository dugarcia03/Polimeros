# Entrega final — PC-SAFT para VLE copolímero + solvente

Reproducción del modelado de equilibrio líquido-vapor con PC-SAFT del artículo:

> Arce, Mattedi & Aznar (2006), *Vapor–liquid equilibrium of copolymer + solvent
> mixtures*, Fluid Phase Equilibria **246**, 52–63.

## Contenido

Dos scripts de Python independientes y autocontenidos (motor + datos + gráficas),
más una carpeta con las figuras que generan.

| Archivo | Qué hace | Sistema |
|---------|----------|---------|
| `metodologia_1.py` | PC-SAFT **metodología 1** (pseudo-monómero) | Benceno + PSBR4.1 (298.15 y 308.15 K) |
| `metodologia_polar.py` | PC-SAFT + **término dipolar** (PCP-SAFT, Gross & Vrabec 2006) | Acetona + PSBR23 y PSBR45 (333.15 K) |
| `figuras/` | Figuras VLE generadas por los scripts | — |

> Nota: la metodología 2 (copolímero de 2 segmentos) no se incluye en esta entrega.
> El sistema benceno + PSBR4.1 no admite M2 porque el artículo no reporta datos PVT
> para calcular sus fracciones de enlace ni sus κij de segmento.

## Cómo ejecutar

### Scripts locales

```bash
MPLCONFIGDIR=/tmp/mpl python metodologia_1.py
MPLCONFIGDIR=/tmp/mpl python metodologia_polar.py
```

### Google Colab

El archivo **`PC_SAFT_Colab.ipynb`** reúne ambos sistemas en un solo notebook dividido en
celdas, con las gráficas mostradas en línea. Para usarlo: súbelo a
[Google Colab](https://colab.research.google.com) (*Archivo → Subir notebook*) y ejecuta
*Entorno de ejecución → Ejecutar todo*. No requiere instalar nada ni subir datos
(`numpy`, `scipy` y `matplotlib` ya vienen en Colab).

Cada script imprime su tabla de desviación %ΔP (Ec. 40) y guarda su figura en `figuras/`.

La carpeta `figuras/` se crea automáticamente **junto al script** (no en el directorio
desde el que se ejecuta), por lo que los scripts funcionan en cualquier PC y desde
cualquier ubicación sin cambios.

## Resultados

**Metodología 1 — Benceno + PSBR4.1** (κij = 0.0202, independiente de T):

| T [K] | %ΔP calc | %ΔP paper |
|-------|:--------:|:---------:|
| 298.15 | 12.97 % | 2.44 % |
| 308.15 | 9.30 % | 2.44 % |

**Término dipolar — Acetona + PSBR** (μ = 2.88 D, dato tabulado, no ajustado):

| Sistema | %ΔP con término polar | %ΔP paper (M1) |
|---------|:---------------------:|:--------------:|
| Acetona + PSBR23 | 20.98 % | 3.04 % |
| Acetona + PSBR45 | 9.57 % | 5.19 % |

## Dependencias

`numpy`, `scipy`, `matplotlib`.

## Referencias

- Arce, Mattedi & Aznar, *Fluid Phase Equilib.* **246** (2006) 52–63.
- Gross & Sadowski, *Ind. Eng. Chem. Res.* **40** (2001) 1244–1260 (constantes universales).
- Gross & Vrabec, *AIChE J.* **52**(3) (2006) 1194–1204 (término dipolar, PCP-SAFT).
- Gupta & Prausnitz, *J. Chem. Eng. Data* **40** (1995) 784–791 (datos acetona).
- Kang et al., *J. Chem. Eng. Data* **47** (2002) 788–791 (datos benceno).
