"""solver.py -- penyelesai difusi 1D eksplisit (FTCS) untuk pelepasan obat dari slab.

Model: du/dt = D d2u/dx2, 0<=x<=L, u(0,t)=u(L,t)=0, u(x,0)=C0.
Stensil interior = Persamaan (8.7):  u_i^(n+1) = u_i^n + alpha (u_{i+1}-2u_i+u_{i-1}).

Dua penempatan titik grid (stensil sama, hanya perlakuan batas berbeda):
  grid="node": titik di x_i = i dx, i=0..N, u_0=u_N=0 sejak n=0 (seperti Lampiran 2).
  grid="cell": titik di x_i = (i-1/2) dx, i=1..N (pusat sel); batas u=0 di sisi sel
               dipenuhi dengan titik hantu u_0 = -u_1 dan u_{N+1} = -u_N.
Keduanya disimpan dalam satu larik berlapis (padding) panjang M+2 dengan faktor
hantu gf: u_0 = gf*u_1, u_{M+1} = gf*u_M  (node: M=N-1, gf=0 ; cell: M=N, gf=-1).
"""
import math
import time
import warnings

import numpy as np


# ----------------------------------------------------------------- solusi analitik
def fraksi_analitik(t, L, D):
    """M(t)/M_inf eksak slab dua sisi terbuka (deret Fourier, Crank 1975).

    Args:
        t: waktu (s), skalar atau larik.
        L: tebal slab (cm).
        D: koefisien difusi (cm^2/s).
    Returns:
        larik fraksi terlepas, tak berdimensi.
    """
    t = np.atleast_1d(np.asarray(t, dtype=float))
    tau = D * t / L ** 2
    out = np.empty_like(t)
    for k, tk in enumerate(tau):
        if tk <= 0:
            out[k] = 0.0
            continue
        nmaks = int(math.ceil(math.sqrt(41.0 / (math.pi ** 2 * tk))))
        nmaks = nmaks + 1 if nmaks % 2 == 0 else nmaks
        n = np.arange(1, nmaks + 2, 2, dtype=float)
        out[k] = 1.0 - (8.0 / math.pi ** 2) * np.sum(
            np.exp(-(n ** 2) * math.pi ** 2 * tk) / n ** 2)
    return out


def profil_analitik(x, t, L, D, C0):
    """Profil konsentrasi eksak u(x,t) slab dua sisi terbuka (deret sinus).

    u = C0 (4/pi) sum_{n ganjil} (1/n) sin(n pi x/L) exp(-n^2 pi^2 D t/L^2).
    """
    x = np.asarray(x, dtype=float)
    tau = D * t / L ** 2
    nmaks = int(math.ceil(math.sqrt(41.0 / (math.pi ** 2 * tau))))
    nmaks = nmaks + 1 if nmaks % 2 == 0 else nmaks
    n = np.arange(1, nmaks + 2, 2, dtype=float)
    return C0 * (4.0 / math.pi) * np.sum(
        np.sin(np.outer(x, n) * math.pi / L) * np.exp(-(n ** 2) * math.pi ** 2 * tau) / n,
        axis=1)


def fraksi_waktu_awal(t, L, D, faktor=4.0):
    """Jangkar 1: M/M_inf = faktor*sqrt(D t/(pi L^2)).

    faktor=4 untuk slab dua sisi (turunan: tiap sisi melepas 2 C0 sqrt(Dt/pi)
    per satuan luas, M_inf = C0 L). Lampiran 2 menuliskan faktor 2 -- lihat
    laporan bagian 4 untuk pengujiannya. Argumen `faktor` dipertahankan supaya
    kedua versi dapat dibandingkan.
    """
    t = np.asarray(t, dtype=float)
    return faktor * np.sqrt(D * t / (math.pi * L ** 2))


def bagi_dua(f, a, b, tol=1e-9, maks_iter=200):
    """Akar f(x)=0 dengan bisection; f(a) dan f(b) harus berbeda tanda."""
    fa, fb = f(a), f(b)
    if fa * fb > 0:
        raise ValueError("akar tidak terkurung pada [a, b]")
    for _ in range(maks_iter):
        m = 0.5 * (a + b)
        fm = f(m)
        if fa * fm <= 0:
            b, fb = m, fm
        else:
            a, fa = m, fm
        if (b - a) < tol:
            break
    return 0.5 * (a + b)


def L_maks_analitik(target, T, D, lo=0.02, hi=2.0):
    """Tebal terbesar L sehingga fraksi analitik pada T masih >= target."""
    return bagi_dua(lambda L: fraksi_analitik(T, L, D)[0] - target, lo, hi, tol=1e-12)


# ------------------------------------------------------------- pengaturan langkah
def atur_langkah(L, N, D, T, alpha):
    """Tentukan dx, dt, jumlah langkah, dan alpha efektif.

    dt dipilih sehingga alpha_efektif <= alpha dan T tepat kelipatan dt.
    Memberi peringatan bila alpha_efektif > 1/2 (batas stabilitas, Pers. 8.9).
    """
    dx = L / N
    dt_maks = alpha * dx ** 2 / D
    nsteps = int(math.ceil(T / dt_maks))
    dt = T / nsteps
    a = D * dt / dx ** 2
    if a > 0.5 + 1e-12:
        warnings.warn(f"alpha={a:.3f} > 1/2: skema eksplisit TIDAK stabil (Pers. 8.9)",
                      RuntimeWarning, stacklevel=2)
    return dx, dt, nsteps, a


def langkah_rekam(nsteps, n_rekam):
    """Indeks langkah rekam berspasi geometri antara 1 dan nsteps."""
    return np.unique(np.round(np.geomspace(1, nsteps, n_rekam)).astype(np.int64))


# ------------------------------------------------------------------ tiga varian langkah
def _maju_python(u, a, gf, kf, k):
    """Varian A: loop Python murni di atas list. Mengembalikan (u, fluks_kumulatif)."""
    M = len(u) - 2
    rel = 0.0
    for _ in range(k):
        u[0] = gf * u[1]
        u[M + 1] = gf * u[M]
        rel += kf * (u[1] + u[M])
        un = [0.0] * (M + 2)
        for i in range(1, M + 1):
            un[i] = u[i] + a * (u[i + 1] - 2.0 * u[i] + u[i - 1])
        u = un
    return u, rel


def _maju_naif(u, a, gf, kf, k):
    """Varian B: irisan numpy dengan larik sementara baru tiap langkah."""
    rel = 0.0
    for _ in range(k):
        u[0] = gf * u[1]
        u[-1] = gf * u[-2]
        rel += kf * (u[1] + u[-2])
        un = u.copy()
        un[1:-1] = u[1:-1] + a * (u[2:] - 2.0 * u[1:-1] + u[:-2])
        u = un
    return u, rel


def _maju_inplace(u, a, gf, kf, k):
    """Varian C: in-place, bentuk (1-2a)u_i + a(u_{i+1}+u_{i-1}), satu larik kerja.

    4 lintasan memori per langkah (add, mul, mul, add) menggantikan 6 pada varian B.
    """
    mid, left, right = u[1:-1], u[:-2], u[2:]
    tmp = np.empty_like(mid)
    b = 1.0 - 2.0 * a
    rel = 0.0
    for _ in range(k):
        if gf != 0.0:
            u[0] = gf * u[1]
            u[-1] = gf * u[-2]
        rel += kf * (u[1] + u[-2])
        np.add(left, right, out=tmp)
        tmp *= a
        mid *= b
        mid += tmp
    return u, rel


_VARIAN = {"python": _maju_python, "naif": _maju_naif, "inplace": _maju_inplace}

# flop per pembaruan satu titik (untuk hitungan operasi pada E2)
FLOP_PER_TITIK = {"python": 5, "naif": 5, "inplace": 4}


# ------------------------------------------------------------------------- simulasi
def simulasi(L, N, D, C0, T, alpha, grid="cell", varian="inplace", t_simpan=(),
             n_rekam=200, noise=0.0, seed=None):
    """Jalankan difusi eksplisit dan rekam pelepasan, massa, dan profil.

    Args:
        L, N: tebal (cm) dan jumlah sel/interval.
        D, C0, T: koefisien difusi, konsentrasi awal, waktu akhir.
        alpha: batas alpha yang diminta (alpha efektif <= nilai ini).
        grid: "node" atau "cell".
        varian: "python" | "naif" | "inplace".
        t_simpan: waktu-waktu (s) tempat profil u(x) disimpan.
        n_rekam: jumlah titik rekam (spasi geometri) untuk deret waktu.
        noise, seed: perturbasi acak relatif pada kondisi awal (hanya bila noise>0).

    Returns:
        dict: t, frac_massa (=1 - S/(C0 L)), frac_fluks (integral fluks batas / (C0 L)),
        resid_diskret ((fluks + S - S0)/S0, kekekalan diskret), resid_C0L
        ((fluks + S - C0 L)/(C0 L)), umin, umaks, x, profil, t_profil, dx, dt, nsteps,
        alpha_eff, M, waktu_cpu.
    """
    if grid not in ("node", "cell"):
        raise ValueError("grid harus 'node' atau 'cell'")
    dx, dt, ns, a = atur_langkah(L, N, D, T, alpha)
    M = N - 1 if grid == "node" else N
    gf = 0.0 if grid == "node" else -1.0
    kf = a * dx * (1.0 - gf)              # fluks keluar per langkah = kf*(u_1+u_M)
    if grid == "node":
        x = dx * np.arange(1, N)
    else:
        x = dx * (np.arange(N) + 0.5)

    u0 = np.full(M + 2, C0)
    u0[0] = u0[-1] = 0.0
    if noise > 0:
        rng = np.random.default_rng(seed)
        u0[1:-1] *= 1.0 + noise * rng.standard_normal(M)
    S0 = dx * u0[1:-1].sum()                 # massa awal DISKRET
    Mtot = C0 * L                            # massa awal FISIS (M_inf)

    u = u0.tolist() if varian == "python" else u0.copy()
    maju = _VARIAN[varian]

    ev = set(langkah_rekam(ns, n_rekam).tolist())
    ev_prof = {}
    for tp in t_simpan:
        s = int(round(tp / dt))
        s = min(max(s, 1), ns)
        ev_prof[s] = tp
        ev.add(s)
    ev.add(ns)
    ev = sorted(ev)

    rec = {k: [] for k in ("t", "frac_massa", "frac_fluks", "resid_diskret",
                           "resid_C0L", "umin", "umaks")}
    profil, t_prof = [], []
    rel, step = 0.0, 0
    t0 = time.perf_counter()
    with np.errstate(over="ignore", invalid="ignore"):
        for e in ev:
            u, r = maju(u, a, gf, kf, e - step)
            rel += r
            step = e
            ua = np.asarray(u)
            inter = ua[1:-1]
            S = dx * inter.sum()
            rec["t"].append(step * dt)
            rec["frac_massa"].append(1.0 - S / Mtot)
            rec["frac_fluks"].append(rel / Mtot)
            rec["resid_diskret"].append((rel + S - S0) / S0)
            rec["resid_C0L"].append((rel + S - Mtot) / Mtot)
            rec["umin"].append(inter.min())
            rec["umaks"].append(np.abs(inter).max())
            if e in ev_prof:
                profil.append(inter.copy())
                t_prof.append(step * dt)
    cpu = time.perf_counter() - t0
    out = {k: np.array(v) for k, v in rec.items()}
    out.update(x=x, profil=np.array(profil), t_profil=np.array(t_prof), dx=dx, dt=dt,
               nsteps=ns, alpha_eff=a, M=M, waktu_cpu=cpu, S0=S0)
    return out


def fraksi_pada_T(L, N, D, C0, T, alpha, grid="cell"):
    """Pelepasan fraksional pada waktu T (varian in-place, rekaman minimal)."""
    r = simulasi(L, N, D, C0, T, alpha, grid=grid, n_rekam=2)
    return r["frac_massa"][-1]


def L_maks_numerik(target, T, D, C0, N, alpha, grid="cell", lo=0.05, hi=0.8, tol=1e-6):
    """Tebal terbesar L (cm) dengan fraksi numerik pada T >= target (bisection)."""
    return bagi_dua(lambda L: fraksi_pada_T(L, N, D, C0, T, alpha, grid) - target,
                    lo, hi, tol=tol)
