# -*- coding: utf-8 -*-
"""
===============================================================================
  PC-SAFT + TERMINO DIPOLAR (PCP-SAFT)  -  Sistema ACETONA + PSBR
===============================================================================

  Base PC-SAFT: Arce, Mattedi & Aznar (2006), Fluid Phase Equilibria 246, 52-63.
  Constantes universales aik/bik: Gross & Sadowski (2001).
  Termino dipolar (EXTENSION, no esta en el paper de Arce):
      Gross & Vrabec (2006), AIChE J. 52(3), 1194-1204  (PCP-SAFT).

  La acetona es un solvente polar (momento dipolar mu = 2.88 D). El paper no
  incluye termino polar; aqui se anade el termino dipolar de Gross & Vrabec,
  usando mu como dato fisico tabulado (NO ajustado), sobre la metodologia 1
  (pseudo-monomero).  Se aplica a los dos copolimeros con datos:
      acetona + PSBR23  (23 % estireno)   y   acetona + PSBR45  (45 % estireno),
  ambos a 333.15 K (datos de Gupta 1995).

  Ecuacion del termino anadido (aproximacion de Pade):
      a_polar = a2 / (1 - a3/a2)
  con a2 (2do orden) y a3 (3er orden) de las interacciones dipolares.

  Salidas:
    - Tabla de %dP con termino polar (stdout).
    - Figura VLE con termino polar: figuras/ACETONA_PSBR_POLAR.png
  Ejecutar:  MPLCONFIGDIR=/tmp/mpl python metodologia_polar.py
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
#  1) CONSTANTES UNIVERSALES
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
KB = 1.380649e-23        # J/K

# --- Coeficientes del termino dipolar (Gross & Vrabec 2006) ---
# Integrales J2 (a_n, b_n) y J3 (c_n). Fila n=0..4: [c0n, c1n, c2n].
ADIP = [
    [ 0.3043504,  0.9534641, -1.1610080],
    [-0.1358131, -1.8396383,  4.5258607],
    [ 1.4493329,  2.0131180,  0.9751222],
    [ 0.3556977, -7.3724958, -12.281038],
    [-2.0653308,  8.2374135,  5.9397575],
]
BDIP = [
    [ 0.2187939, -0.5873164,  3.4869576],
    [-1.1896431,  1.2489132, -14.915974],
    [ 1.1626889, -0.5085280,  15.372022],
    [ 0.0,         0.0,         0.0      ],
    [ 0.0,         0.0,         0.0      ],
]
CDIP = [
    [-0.0646774, -0.9520876, -0.6260979],
    [ 0.1975882,  2.9924258,  1.2924686],
    [-0.8087562, -2.3802636,  1.6542444],
    [ 0.6902849, -0.2701261, -3.4396744],
    [ 0.0,         0.0,         0.0      ],
]


# =============================================================================
#  2) MOTOR PC-SAFT + TERMINO DIPOLAR  (componentes de 1 segmento)
# =============================================================================
class Componente:
    def __init__(self, nombre, m, sigma, eps_k, dipm=0.0):
        self.nombre = nombre
        self.m = m            # numero de segmentos
        self.sigma = sigma    # Angstrom
        self.eps_k = eps_k    # K
        self.dipm = dipm      # momento dipolar [Debye]; 0 = no polar
        self.polar = (dipm > 0.0)


class PCSAFT:
    # Factor de conversion de mu[Debye]^2 / (eps_k[K] sigma[A]^3) a adimensional:
    #   mu~^2 = mu^2 / (m eps k_B sigma^3 4 pi eps0), con mu en C*m, sigma en m.
    #   Consolidado con mu en Debye y sigma en Angstrom -> factor 7242.97.
    _MU2FAC = (3.33564e-30 ** 2) / (KB * (1.0e-10) ** 3 * 4.0 * math.pi * 8.8541878128e-12)

    def __init__(self, componentes, kij_matrix, usar_polar=True):
        self.c = componentes
        self.nc = len(componentes)
        self.kij = kij_matrix
        self.usar_polar = usar_polar

    def d_i(self, i, T):
        s = self.c[i]
        return s.sigma * (1.0 - 0.12 * math.exp(-3.0 * s.eps_k / T))

    def m_bar(self, x):
        return sum(x[i] * self.c[i].m for i in range(self.nc))

    def zeta(self, x, rho, T):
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
        z2, z3 = z[2], z[3]
        di, dj = self.d_i(i, T), self.d_i(j, T)
        dd = di * dj / (di + dj)
        return (1.0 / (1.0 - z3)
                + dd * 3.0 * z2 / (1.0 - z3) ** 2
                + dd ** 2 * 2.0 * z2 ** 2 / (1.0 - z3) ** 3)

    def a_hc(self, x, rho, T):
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
        return 1.0 / (1.0
                      + mb * (8.0 * eta - 2.0 * eta ** 2) / (1.0 - eta) ** 4
                      + (1.0 - mb) * (20.0 * eta - 27.0 * eta ** 2
                                      + 12.0 * eta ** 3 - 2.0 * eta ** 4)
                      / ((1.0 - eta) * (2.0 - eta)) ** 2)

    def _eps_sigma_cross(self, i, j):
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
        mb = self.m_bar(x)
        eta = self.zeta(x, rho, T)[3]
        I1, I2 = self._I1_I2(mb, eta)
        C1 = self._C1(mb, eta)
        a1 = -2.0 * math.pi * rho * I1 * self._m2es(x, T, 1)
        a2 = -math.pi * rho * mb * C1 * I2 * self._m2es(x, T, 2)
        return a1 + a2

    # ---- termino dipolar (Gross & Vrabec 2006): a_polar = a2/(1 - a3/a2) ----
    def _mu2_red(self, seg):
        return seg.dipm ** 2 * self._MU2FAC / (seg.m * seg.eps_k * seg.sigma ** 3)

    def a_polar(self, x, rho, T):
        pol = [i for i in range(self.nc) if self.c[i].polar]
        if not pol:
            return 0.0
        eta = self.zeta(x, rho, T)[3]

        def J2(mij, epsij):
            s = 0.0
            for n in range(5):
                an = ADIP[n][0] + (mij-1)/mij*ADIP[n][1] + (mij-1)/mij*(mij-2)/mij*ADIP[n][2]
                bn = BDIP[n][0] + (mij-1)/mij*BDIP[n][1] + (mij-1)/mij*(mij-2)/mij*BDIP[n][2]
                s += (an + bn * epsij / T) * eta ** n
            return s

        def J3(mijk):
            s = 0.0
            for n in range(5):
                cn = CDIP[n][0] + (mijk-1)/mijk*CDIP[n][1] + (mijk-1)/mijk*(mijk-2)/mijk*CDIP[n][2]
                s += cn * eta ** n
            return s

        a2 = 0.0
        for i in pol:
            si = self.c[i]; mu2i = self._mu2_red(si)
            for j in pol:
                sj = self.c[j]; mu2j = self._mu2_red(sj)
                mij = min(math.sqrt(si.m * sj.m), 2.0)
                sigij = 0.5 * (si.sigma + sj.sigma)
                epsij = math.sqrt(si.eps_k * sj.eps_k)
                a2 += x[i] * x[j] * (si.eps_k / T) * (sj.eps_k / T) \
                      * si.sigma**3 * sj.sigma**3 / sigij**3 \
                      * mu2i * mu2j * J2(mij, epsij)
        a2 *= -math.pi * rho

        a3 = 0.0
        for i in pol:
            si = self.c[i]; mu2i = self._mu2_red(si)
            for j in pol:
                sj = self.c[j]; mu2j = self._mu2_red(sj)
                sij = 0.5 * (si.sigma + sj.sigma)
                for k in pol:
                    sk = self.c[k]; mu2k = self._mu2_red(sk)
                    sik = 0.5 * (si.sigma + sk.sigma); sjk = 0.5 * (sj.sigma + sk.sigma)
                    mijk = min((si.m * sj.m * sk.m) ** (1.0/3.0), 2.0)
                    a3 += x[i] * x[j] * x[k] * (si.eps_k/T)*(sj.eps_k/T)*(sk.eps_k/T) \
                          * si.sigma**3 * sj.sigma**3 * sk.sigma**3 / (sij*sik*sjk) \
                          * mu2i * mu2j * mu2k * J3(mijk)
        a3 *= -4.0 / 3.0 * math.pi**2 * rho**2

        if abs(a2) < 1e-300:
            return 0.0
        return a2 / (1.0 - a3 / a2)

    def a_res(self, x, rho, T):
        a = self.a_hc(x, rho, T) + self.a_disp(x, rho, T)          # Ec. 21
        if self.usar_polar and any(c.polar for c in self.c):
            a += self.a_polar(x, rho, T)                           # + dipolar
        return a

    def Z(self, x, rho, T):
        drho = 1e-6 * rho
        return 1.0 + rho * (self.a_res(x, rho + drho, T)
                            - self.a_res(x, rho - drho, T)) / (2.0 * drho)

    def pressure(self, x, rho, T):
        return self.Z(x, rho, T) * (rho * 1e30) * KB * T

    def ln_phi(self, x, rho, T):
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
#  3) PARAMETROS Y DATOS  -  ACETONA + PSBR23 / PSBR45
# =============================================================================
# Acetona (Tabla 4b): (m_MW, sigma, eps_k, MW) + momento dipolar [Debye]
ACETONA = {"m_MW": 0.037879, "sigma": 3.4956, "eps_k": 272.26, "MW": 58.08, "dipm": 2.88}
# Pseudo-monomeros (Tabla 5 + MW Tabla 3): (m_MW, sigma, eps_k, MW_copol)
COP = {
    "PSBR23": {"m_MW": 0.043119, "sigma": 3.5212, "eps_k": 229.01, "MW": 720000, "x_str": 23},
    "PSBR45": {"m_MW": 0.039562, "sigma": 3.6072, "eps_k": 246.00, "MW": 600000, "x_str": 45},
}
# kij (Tabla 6) y %dP reportado por el paper (metodologia 1)
KIJ = {"PSBR23": 0.0122, "PSBR45": 0.0130}
DP_PAPER = {"PSBR23": 3.04, "PSBR45": 5.19}
T_SIST = 333.15

# Datos experimentales (Gupta 1995): (w1, P[MPa])
DATA = {
    "PSBR23": [(0.009, 0.0127), (0.021, 0.0264), (0.037, 0.0407), (0.062, 0.0548),
               (0.092, 0.0685), (0.128, 0.0813), (0.147, 0.0848), (0.183, 0.0915),
               (0.231, 0.0979)],
    "PSBR45": [(0.009, 0.0127), (0.023, 0.0264), (0.044, 0.0407), (0.069, 0.0548),
               (0.101, 0.0685), (0.140, 0.0813), (0.163, 0.0848), (0.197, 0.0915),
               (0.258, 0.0979)],
}


# =============================================================================
#  4) CONSTRUCCION, CONVERSION Y CALCULO
# =============================================================================
def _modelos(cop_key, usar_polar=True):
    dip = ACETONA["dipm"] if usar_polar else 0.0
    solv = Componente("ACETONA", ACETONA["m_MW"] * ACETONA["MW"],
                      ACETONA["sigma"], ACETONA["eps_k"], dip)
    c = COP[cop_key]
    cop = Componente(cop_key, c["m_MW"] * c["MW"], c["sigma"], c["eps_k"])
    kij = KIJ[cop_key]
    ml = PCSAFT([solv, cop], [[0.0, kij], [kij, 0.0]], usar_polar=usar_polar)
    mv = PCSAFT([solv], [[0.0]], usar_polar=usar_polar)
    return ml, mv


def _w1_a_x1(w1, cop_key):
    ns = w1 / ACETONA["MW"]
    nc = (1.0 - w1) / COP[cop_key]["MW"]
    return ns / (ns + nc)


def dp_sistema(cop_key, usar_polar=True):
    ml, mv = _modelos(cop_key, usar_polar)
    s = 0.0; n = 0
    for w1, Pexp in DATA[cop_key]:
        x1 = _w1_a_x1(w1, cop_key)
        try:
            Pc = presion_de_burbuja(ml, mv, T_SIST, x1)
        except Exception:
            Pc = None
        if Pc and Pc > 0:
            s += abs(Pc - Pexp) / Pexp; n += 1
    return (100.0 * s / n if n else None)


def curva(cop_key, usar_polar=True, npts=40):
    ml, mv = _modelos(cop_key, usar_polar)
    pts = DATA[cop_key]
    wmin = min(p[0] for p in pts); wmax = max(p[0] for p in pts)
    ws = np.linspace(max(wmin * 0.5, 1e-4), wmax * 1.05, npts)
    wok, Pok = [], []
    for w1 in ws:
        x1 = _w1_a_x1(float(w1), cop_key)
        try:
            P = presion_de_burbuja(ml, mv, T_SIST, x1)
        except Exception:
            P = None
        if P and P > 0:
            wok.append(float(w1)); Pok.append(P)
    return wok, Pok


# =============================================================================
#  5) GRAFICA Y PROGRAMA PRINCIPAL
# =============================================================================
COLORS = {"PSBR23": "#1f77b4", "PSBR45": "#ff7f0e"}
MARKERS = {"PSBR23": "o", "PSBR45": "s"}


def graficar(out="figuras"):
    # La carpeta de figuras se crea JUNTO AL SCRIPT (no en el directorio de
    # trabajo actual), usando la ruta del propio archivo. Asi funciona en
    # cualquier PC y sin importar desde donde se ejecute.
    outdir = os.path.join(os.path.dirname(os.path.abspath(__file__)), out)
    os.makedirs(outdir, exist_ok=True)
    fig, ax = plt.subplots(figsize=(8, 6))
    for cop in ["PSBR23", "PSBR45"]:
        pts = DATA[cop]
        col = COLORS[cop]; mk = MARKERS[cop]
        ax.plot([p[0] for p in pts], [p[1] for p in pts], mk, color=col, ms=7,
                markerfacecolor="white", markeredgewidth=1.4,
                label="%s exp (T=%.1f K)" % (cop, T_SIST))
        w, P = curva(cop, usar_polar=True)
        if w:
            ax.plot(w, P, "-", color=col, lw=2.0, label="%s + polar" % cop)
    ax.set_xlabel("Fraccion masica de acetona  $w_1$")
    ax.set_ylabel("Presion  $P$  (MPa)")
    ax.set_title("Acetona + PSBR (23 %% y 45 %% estireno) a %.2f K\n"
                 "PC-SAFT + termino dipolar (Gross & Vrabec 2006), $\\mu$ = %.2f D"
                 % (T_SIST, ACETONA["dipm"]))
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=9, title="Copolimero")
    fig.tight_layout()
    path = os.path.join(outdir, "ACETONA_PSBR_POLAR.png")
    fig.savefig(path, dpi=140)
    plt.close(fig)
    print("Figura guardada en:", path)


def main():
    print("=" * 62)
    print("  TERMINO DIPOLAR (Gross & Vrabec 2006) - Acetona + PSBR")
    print("  mu(acetona) = %.2f D  (dato tabulado, no ajustado)" % ACETONA["dipm"])
    print("=" * 62)
    print("%-16s %10s %12s %10s" % ("Sistema", "x_estireno", "dP_polar%", "dP_paper%"))
    print("-" * 62)
    for cop in ["PSBR23", "PSBR45"]:
        dp = dp_sistema(cop, usar_polar=True)
        print("%-16s %9d%% %11.2f %10.2f"
              % ("Acetona+" + cop, COP[cop]["x_str"],
                 dp if dp else float("nan"), DP_PAPER[cop]))
    print("-" * 62)
    graficar()


if __name__ == "__main__":
    main()
