# -*- coding: utf-8 -*-
"""
===============================================================================
  PC-SAFT - METODOLOGIA 1 (pseudo-monomero)  -  Sistema BENCENO + PSBR4.1
===============================================================================

  Arce, Mattedi & Aznar (2006), Fluid Phase Equilibria 246, 52-63.
  Constantes universales aik/bik: Gross & Sadowski (2001).

  Metodologia 1: el copolimero se representa como UN solo segmento "promedio"
  (pseudo-monomero, Tabla 5) con un unico parametro de interaccion kij
  solvente-copolimero (Tabla 6), independiente de la temperatura.

  Este script es AUTOCONTENIDO (motor + datos + calculo + grafica) y cubre
  unicamente el sistema benceno + poli(estireno-co-butadieno) con 4.1 % de
  estireno (PSBR4.1), en dos isotermas: 298.15 K y 308.15 K (datos de Kang 2002).

  Salidas:
    - Tabla de %dP por isoterma (stdout).
    - Figura VLE: figuras/BENCENO_PSBR41_M1.png
  Ejecutar:  MPLCONFIGDIR=/tmp/mpl python metodologia_1.py
===============================================================================
"""
import os
os.environ.setdefault("MPLCONFIGDIR", "/tmp/mpl")
import math
import numpy as np
from scipy.optimize import brentq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


# =============================================================================
#  1) CONSTANTES UNIVERSALES  (Gross & Sadowski 2001)
# =============================================================================
A_COEF = [
    [0.9105631445, -0.3084016918, -0.0906148351],
    [0.6361281449,  0.1860531159,  0.4527842806],
    [2.6861347891, -2.5030047259,  0.5962700728],
    [-26.547362491, 21.419793629, -1.7241829131],
    [97.759208784, -65.255885330, -4.1302112531],
    [-159.59154087, 83.318680481, 13.776631870],
    [91.297774084, -33.746922930, -8.6728470368],
]
B_COEF = [
    [0.7240946941, -0.5755498075,  0.0976883116],
    [2.2382791861,  0.6995095521, -0.2557574982],
    [-4.0025849485, 3.8925673390, -9.1558561530],
    [-21.003576815, -17.215471648, 20.642075974],
    [26.855641363,  192.67226447, -38.804430052],
    [206.55133841, -161.82646165,  93.626774077],
    [-355.60235612, -165.20769346, -29.666905585],
]
KB = 1.380649e-23        # J/K (constante de Boltzmann)


# =============================================================================
#  2) MOTOR PC-SAFT  (Ecs. 21-39 del paper; componentes de 1 segmento)
# =============================================================================
class Componente:
    """Molecula de un solo tipo de segmento (solvente o pseudo-monomero)."""
    def __init__(self, nombre, m, sigma, eps_k):
        self.nombre = nombre
        self.m = m            # numero de segmentos
        self.sigma = sigma    # Angstrom
        self.eps_k = eps_k    # K


class PCSAFT:
    def __init__(self, componentes, kij_matrix):
        self.c = componentes
        self.nc = len(componentes)
        self.kij = kij_matrix

    def d_i(self, i, T):
        """Ec. 26: diametro dependiente de T."""
        s = self.c[i]
        return s.sigma * (1.0 - 0.12 * math.exp(-3.0 * s.eps_k / T))

    def m_bar(self, x):
        """Ec. 24: m promedio."""
        return sum(x[i] * self.c[i].m for i in range(self.nc))

    def zeta(self, x, rho, T):
        """Ec. 25: zeta_k, k=0..3.  rho en 1/A^3."""
        z = [0.0, 0.0, 0.0, 0.0]
        for k in range(4):
            s = 0.0
            for i in range(self.nc):
                s += x[i] * self.c[i].m * self.d_i(i, T) ** k
            z[k] = math.pi / 6.0 * rho * s
        return z

    def a_hs(self, z):
        z0, z1, z2, z3 = z
        return (1.0 / z0) * (3.0 * z1 * z2 / (1.0 - z3)
                             + z2 ** 3 / (z3 * (1.0 - z3) ** 2)
                             + (z2 ** 3 / z3 ** 2 - z0) * math.log(1.0 - z3))

    def g_hs(self, i, j, z, T):
        """Ec. 23: funcion de distribucion radial en el contacto."""
        z2, z3 = z[2], z[3]
        di, dj = self.d_i(i, T), self.d_i(j, T)
        dd = di * dj / (di + dj)
        return (1.0 / (1.0 - z3)
                + dd * 3.0 * z2 / (1.0 - z3) ** 2
                + dd ** 2 * 2.0 * z2 ** 2 / (1.0 - z3) ** 3)

    def a_hc(self, x, rho, T):
        """Ec. 22: cadena dura (B=1 para cada componente de 1 segmento)."""
        z = self.zeta(x, rho, T)
        a = self.m_bar(x) * self.a_hs(z)
        for i in range(self.nc):
            a -= x[i] * (self.c[i].m - 1.0) * math.log(self.g_hs(i, i, z, T))
        return a

    def _ab(self, mb):
        a, b = [], []
        for k in range(7):
            a.append(A_COEF[k][0] + (mb - 1.0) / mb * A_COEF[k][1]
                     + (mb - 1.0) / mb * (mb - 2.0) / mb * A_COEF[k][2])
            b.append(B_COEF[k][0] + (mb - 1.0) / mb * B_COEF[k][1]
                     + (mb - 1.0) / mb * (mb - 2.0) / mb * B_COEF[k][2])
        return a, b

    def _I1_I2(self, mb, eta):
        a, b = self._ab(mb)
        I1 = sum(a[k] * eta ** k for k in range(7))
        I2 = sum(b[k] * eta ** k for k in range(7))
        return I1, I2

    def _C1(self, mb, eta):
        """Ec. 30."""
        return 1.0 / (1.0
                      + mb * (8.0 * eta - 2.0 * eta ** 2) / (1.0 - eta) ** 4
                      + (1.0 - mb) * (20.0 * eta - 27.0 * eta ** 2
                                      + 12.0 * eta ** 3 - 2.0 * eta ** 4)
                      / ((1.0 - eta) * (2.0 - eta)) ** 2)

    def _eps_sigma_cross(self, i, j):
        """Ec. 33: reglas de combinacion (Lorentz-Berthelot con kij)."""
        sig = 0.5 * (self.c[i].sigma + self.c[j].sigma)
        eps = math.sqrt(self.c[i].eps_k * self.c[j].eps_k) * (1.0 - self.kij[i][j])
        return eps, sig

    def _m2es(self, x, T, power):
        s = 0.0
        for i in range(self.nc):
            for j in range(self.nc):
                eps, sig = self._eps_sigma_cross(i, j)
                s += (x[i] * x[j] * self.c[i].m * self.c[j].m
                      * (eps / T) ** power * sig ** 3)
        return s

    def a_disp(self, x, rho, T):
        """Ecs. 27-29: dispersion."""
        mb = self.m_bar(x)
        eta = self.zeta(x, rho, T)[3]
        I1, I2 = self._I1_I2(mb, eta)
        C1 = self._C1(mb, eta)
        a1 = -2.0 * math.pi * rho * I1 * self._m2es(x, T, 1)
        a2 = -math.pi * rho * mb * C1 * I2 * self._m2es(x, T, 2)
        return a1 + a2

    def a_res(self, x, rho, T):
        """Ec. 21: benceno y SBR no asocian -> solo hc + dispersion."""
        return self.a_hc(x, rho, T) + self.a_disp(x, rho, T)

    def Z(self, x, rho, T):
        drho = 1e-6 * rho
        return 1.0 + rho * (self.a_res(x, rho + drho, T)
                            - self.a_res(x, rho - drho, T)) / (2.0 * drho)

    def pressure(self, x, rho, T):
        """P en Pa.  rho en 1/A^3."""
        return self.Z(x, rho, T) * (rho * 1e30) * KB * T

    def ln_phi(self, x, rho, T):
        """Ecs. 34-35: coeficiente de fugacidad."""
        ares = self.a_res(x, rho, T)
        Z = self.Z(x, rho, T)
        lnZ = math.log(Z)
        h = 1e-7
        dadx = []
        for i in range(self.nc):
            xp = list(x); xp[i] += h
            xm = list(x); xm[i] -= h
            dadx.append((self.a_res(xp, rho, T) - self.a_res(xm, rho, T)) / (2.0 * h))
        sdx = sum(x[j] * dadx[j] for j in range(self.nc))
        return [ares + (Z - 1.0) + dadx[i] - sdx - lnZ for i in range(self.nc)]


# -----------------------------------------------------------------------------
#  Densidad a (T,P) y presion de burbuja (Ec. 39)
# -----------------------------------------------------------------------------
def resolver_densidad(model, x, T, P_pa, fase):
    suma = sum(x[i] * model.c[i].m * model.d_i(i, T) ** 3 for i in range(model.nc))
    coef = math.pi / 6.0 * suma
    rho_de_eta = lambda eta: eta / coef
    if fase == "liq":
        etas = [0.5, 0.45, 0.4, 0.35, 0.3, 0.25, 0.2, 0.15, 0.1,
                0.05, 0.02, 0.01, 1e-3, 1e-4]
    else:
        etas = [1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 0.01, 0.05, 0.1]

    def P(rho):
        return model.pressure(x, rho, T) - P_pa

    prev_r = rho_de_eta(etas[0]); prev_v = P(prev_r)
    for e in etas[1:]:
        r = rho_de_eta(e); v = P(r)
        if prev_v * v < 0:
            lo, hi = sorted((prev_r, r))
            try:
                return brentq(P, lo, hi, rtol=1e-12, maxiter=100)
            except Exception:
                return None
        prev_r, prev_v = r, v
    return None


def presion_de_burbuja(model_liq, model_vap, T, x1):
    x = [x1, 1.0 - x1]

    def residual(P_pa):
        rl = resolver_densidad(model_liq, x, T, P_pa, "liq")
        if rl is None:
            return None
        lnphi_l = model_liq.ln_phi(x, rl, T)[0]
        rv = resolver_densidad(model_vap, [1.0], T, P_pa, "vap")
        if rv is None:
            return None
        lnphi_v = model_vap.ln_phi([1.0], rv, T)[0]
        return (math.log(x1) + lnphi_l) - lnphi_v      # Ec. 39

    P_grid = np.logspace(math.log10(1.0e1), math.log10(2.0e6), 36)
    prev_P = prev_f = None
    bracket = None
    for P_pa in P_grid:
        f = residual(float(P_pa))
        if f is None:
            prev_P = prev_f = None
            continue
        if prev_f is not None and prev_f * f < 0:
            bracket = (prev_P, float(P_pa))
            break
        prev_P, prev_f = float(P_pa), f
    if bracket is None:
        return None
    lo, hi = bracket
    try:
        return brentq(lambda P: residual(P), lo, hi,
                      xtol=1e-2, rtol=1e-9, maxiter=60) / 1e6   # MPa
    except Exception:
        return None


# =============================================================================
#  3) PARAMETROS Y DATOS  -  SOLO BENCENO + PSBR4.1
# =============================================================================
# Solvente (Tabla 4b): (m_MW, sigma, eps_k, MW)
BENCENO = {"m_MW": 0.032712, "sigma": 3.5878, "eps_k": 281.55, "MW": 78.12}
# Pseudo-monomero PSBR4.1 (Tabla 5 + MW Tabla 3): (m_MW, sigma, eps_k, MW_copol)
PSBR41 = {"m_MW": 0.045562, "sigma": 3.4622, "eps_k": 217.35, "MW": 100000}
# kij (Tabla 6), independiente de T
KIJ = 0.0202
DP_PAPER = 2.44   # %dP reportado por el paper para este sistema

# Datos experimentales (Kang 2002, formato p/p^s convertido a MPa con Psat benceno)
DATA = {
    308.15: [(0.0471, 0.00395), (0.0756, 0.00593), (0.1044, 0.00778),
             (0.125, 0.00877), (0.1442, 0.00946), (0.1959, 0.01178),
             (0.2289, 0.01284), (0.2637, 0.01414), (0.3098, 0.01544),
             (0.3742, 0.01649), (0.4297, 0.01729)],
    298.15: [(0.0459, 0.00225), (0.08, 0.00396), (0.1117, 0.00494),
             (0.1364, 0.00580), (0.1656, 0.00672), (0.1864, 0.00764),
             (0.3014, 0.00976), (0.37, 0.01075), (0.4275, 0.01148)],
}


# =============================================================================
#  4) CONSTRUCCION DE MODELOS, CONVERSION Y CALCULO
# =============================================================================
def _modelos():
    solv = Componente("BENCENO", BENCENO["m_MW"] * BENCENO["MW"],
                      BENCENO["sigma"], BENCENO["eps_k"])
    cop = Componente("PSBR4.1", PSBR41["m_MW"] * PSBR41["MW"],
                     PSBR41["sigma"], PSBR41["eps_k"])
    ml = PCSAFT([solv, cop], [[0.0, KIJ], [KIJ, 0.0]])
    mv = PCSAFT([solv], [[0.0]])
    return ml, mv


def _w1_a_x1(w1):
    ns = w1 / BENCENO["MW"]
    nc = (1.0 - w1) / PSBR41["MW"]
    return ns / (ns + nc)


def dp_isoterma(T, pts):
    """%dP (Ec. 40) para una isoterma; devuelve (dp%, lista_de_cocientes)."""
    ml, mv = _modelos()
    s = 0.0; n = 0; ratios = []
    for w1, Pexp in pts:
        x1 = _w1_a_x1(w1)
        try:
            Pc = presion_de_burbuja(ml, mv, T, x1)
        except Exception:
            Pc = None
        if Pc and Pc > 0:
            s += abs(Pc - Pexp) / Pexp; n += 1
            ratios.append(Pc / Pexp)
    return (100.0 * s / n if n else None), ratios


def curva(T, pts, npts=40):
    ml, mv = _modelos()
    wmin = min(p[0] for p in pts); wmax = max(p[0] for p in pts)
    ws = np.linspace(max(wmin * 0.5, 1e-4), wmax * 1.05, npts)
    wok, Pok = [], []
    for w1 in ws:
        x1 = _w1_a_x1(float(w1))
        try:
            P = presion_de_burbuja(ml, mv, T, x1)
        except Exception:
            P = None
        if P and P > 0:
            wok.append(float(w1)); Pok.append(P)
    return wok, Pok


# =============================================================================
#  5) GRAFICA Y PROGRAMA PRINCIPAL
# =============================================================================
COLORS = {298.15: "#1f77b4", 308.15: "#ff7f0e"}
MARKERS = {298.15: "o", 308.15: "s"}


def graficar(out="figuras"):
    # La carpeta de figuras se crea JUNTO AL SCRIPT (no en el directorio de
    # trabajo actual), usando la ruta del propio archivo. Asi funciona en
    # cualquier PC y sin importar desde donde se ejecute.
    outdir = os.path.join(os.path.dirname(os.path.abspath(__file__)), out)
    os.makedirs(outdir, exist_ok=True)
    fig, ax = plt.subplots(figsize=(8, 6))
    for T in sorted(DATA):
        pts = DATA[T]
        col = COLORS[T]; mk = MARKERS[T]
        ax.plot([p[0] for p in pts], [p[1] for p in pts], mk, color=col, ms=7,
                markerfacecolor="white", markeredgewidth=1.4,
                label="Exp. T=%.2f K" % T)
        w, P = curva(T, pts)
        if w:
            ax.plot(w, P, "-", color=col, lw=2.0, label="PC-SAFT M1 T=%.2f K" % T)
    ax.set_xlabel("Fraccion masica de benceno  $w_1$")
    ax.set_ylabel("Presion  $P$  (MPa)")
    ax.set_title("Benceno + poli(estireno-co-butadieno) (PSBR4.1)\n"
                 "Metodologia 1 (pseudo-monomero), $k_{ij}$ = %.4f" % KIJ)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=9)
    fig.tight_layout()
    path = os.path.join(outdir, "BENCENO_PSBR41_M1.png")
    fig.savefig(path, dpi=140)
    plt.close(fig)
    print("Figura guardada en:", path)


def main():
    print("=" * 60)
    print("  METODOLOGIA 1 (pseudo-monomero) - Benceno + PSBR4.1")
    print("=" * 60)
    print("%-9s %8s %10s %10s %14s" % ("T[K]", "kij", "dP_calc%", "dP_paper%", "Pcalc/Pexp"))
    print("-" * 60)
    for T in sorted(DATA):
        dp, ratios = dp_isoterma(T, DATA[T])
        rng = "%.2f-%.2f" % (min(ratios), max(ratios)) if ratios else "-"
        print("%-9.2f %8.4f %9.2f %10.2f %14s"
              % (T, KIJ, dp if dp else float("nan"), DP_PAPER, rng))
    print("-" * 60)
    graficar()


if __name__ == "__main__":
    main()
