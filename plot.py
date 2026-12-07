"""plot.py -- membuat semua gambar HANYA dari berkas di data/ (syarat E4).

Tidak ada simulasi dijalankan di sini dan tidak ada variabel sesi yang dipakai.
Jalankan sendiri:  python run_all.py --plot-only
"""
import csv
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import params as P

plt.rcParams.update({"font.size": 8.5, "axes.grid": True, "grid.alpha": 0.3,
                     "axes.titlesize": 9, "legend.fontsize": 7.5, "figure.dpi": 100})
W = ["#1f4e79", "#c0392b", "#2e8b57", "#d68910", "#6c3483"]


def _csv(nama):
    with open(os.path.join(P.DATA, nama)) as f:
        rd = csv.DictReader(f)
        return [{k: _f(v) for k, v in r.items()} for r in rd]


def _f(v):
    try:
        return float(v)
    except ValueError:
        return v


def _col(rows, k):
    return np.array([r[k] for r in rows], dtype=float)


def _json(nama):
    p = os.path.join(P.DATA, nama)
    if not os.path.exists(p):
        return None
    with open(p) as f:
        return json.load(f)


def _simpan(fig, nama):
    os.makedirs(P.FIG, exist_ok=True)
    fig.savefig(os.path.join(P.FIG, nama), dpi=200, bbox_inches="tight")
    plt.close(fig)


def _segitiga(ax, x0, y0, p, label, faktor=3.0, naik=False):
    """Segitiga kemiringan p pada sumbu log-log mulai dari (x0, y0)."""
    x1 = x0 * faktor
    y1 = y0 * faktor ** p
    ax.plot([x0, x1, x1, x0], [y0, y0, y1, y0], color="0.35", lw=0.8)
    ax.text(x1 * 1.08, np.sqrt(y0 * y1), label, color="0.25", va="center")


# ------------------------------------------------------------- Gambar 1
def gambar_profil_pelepasan():
    z = np.load(os.path.join(P.DATA, "profil.npz"))
    tb = np.load(os.path.join(P.DATA, "studi_tebal.npz"))
    ja = _csv("jangkar_sqrt_t.csv")
    L, x = float(z["L"]), z["x"]
    fig, ax = plt.subplots(1, 3, figsize=(11, 3.2))
    for k, t in enumerate(z["t_profil"]):
        ax[0].plot(x * 10, z["eksak"][k], "-", color=W[k], lw=1.2)
        ax[0].plot(x[::8] * 10, z["profil"][k][::8], "o", color=W[k], ms=3.2,
                   label=f"t = {t:.0f} s")
    ax[0].set(xlabel="x (mm)", ylabel="u (mg/cm³)",
              title=f"(a) Profil konsentrasi, L = {L*10:.3f} mm".replace(".", ","))
    ax[0].plot([], [], "k-", lw=1.2, label="eksak (deret)")
    ax[0].legend(loc="lower center")
    # (b) kurva pelepasan, L=0.25
    k = list(tb["L_studi"]).index(0.25)
    t, num, eks = tb[f"t_{k}"], tb[f"num_{k}"], tb[f"eks_{k}"]
    ax[1].loglog(t, num, "o", ms=2.5, color=W[0], label="numerik (N=200)")
    ax[1].loglog(t, eks, "-", color="k", lw=0.8, label="eksak (deret)")
    ax[1].loglog(t, 4 * np.sqrt(P.D * t / (np.pi * 0.25 ** 2)), "--", color=W[2],
                 label=r"$4\sqrt{Dt/\pi L^2}$")
    ax[1].loglog(t, 2 * np.sqrt(P.D * t / (np.pi * 0.25 ** 2)), ":", color=W[1],
                 label=r"$2\sqrt{Dt/\pi L^2}$ (Lamp. 2)")
    ax[1].set(xlabel="t (s)", ylabel=r"$M(t)/M_\infty$", ylim=(0.02, 1.2), xlim=(3, 4500),
              title="(b) Pelepasan kumulatif, L = 2,5 mm")
    ax[1].legend(loc="upper left")
    # (c) rasio terhadap kedua jangkar
    tt = _col(ja, "t_s")
    num = _col(ja, "numerik")
    ax[2].plot(tt, num / _col(ja, "jangkar_faktor4"), color=W[2], label="numerik / faktor 4")
    ax[2].plot(tt, num / _col(ja, "jangkar_faktor2"), color=W[1], label="numerik / faktor 2")
    ax[2].set(xlabel="t (s)", ylabel="rasio", ylim=(0.9, 2.1),
              title="(c) Uji jangkar √t, L = 2,528 mm, N=640")
    ax[2].legend(loc="center right")
    ax[2].text(0.03, 0.55, f"rata-rata: {np.mean(num / _col(ja, 'jangkar_faktor4')):.5f}".replace(".", ",")
               + "\n" + f"rata-rata: {np.mean(num / _col(ja, 'jangkar_faktor2')):.5f}".replace(".", ","),
               transform=ax[2].transAxes, fontsize=7.5, va="center",
               bbox=dict(fc="w", ec="0.7", lw=0.5))
    fig.tight_layout()
    _simpan(fig, "fig1_profil_pelepasan.png")


# ------------------------------------------------------------- Gambar 2
def gambar_stabilitas():
    z = np.load(os.path.join(P.DATA, "stabilitas.npz"))
    mc = _csv("kekekalan_massa.csv")
    fig, ax = plt.subplots(1, 3, figsize=(11, 3.2))
    x = z["x"] * 10
    h1, = ax[0].plot(x, z["profil_aman"], "-o", ms=2.5, color=W[0], label=r"$\alpha$ = 0,40 (sumbu kiri)")
    ax[0].set(xlabel="x (mm)", ylabel="u (mg/cm³)", title="(a) Profil pada T_obs, N = 40")
    a2 = ax[0].twinx()
    h2, = a2.plot(x, z["profil_langgar"], "-s", ms=2.5, color=W[1],
                  label=r"$\alpha$ = 0,60 (sumbu kanan)")
    a2.set_ylabel("u (mg/cm³), α = 0,60", color=W[1])
    a2.grid(False)
    a2.ticklabel_format(axis="y", style="sci", scilimits=(0, 0))
    ax[0].set_ylim(-5, 95)
    ax[0].legend(handles=[h1, h2], loc="upper center", framealpha=0.95)
    ax[1].semilogy(z["t_aman"], z["umaks_aman"], color=W[0], label=r"$\alpha$ = 0,40")
    ax[1].semilogy(z["t_langgar"], z["umaks_langgar"], color=W[1], label=r"$\alpha$ = 0,60")
    ax[1].axhline(P.C0, color="0.4", ls=":", lw=0.9)
    ax[1].text(1300, P.C0 * 40, "C₀ = 106 (batas atas fisis)", color="0.3")
    ax[1].set(xlabel="t (s)", ylabel=r"max |u| (mg/cm³)",
              title="(b) Amplitudo maksimum terhadap waktu")
    ax[1].legend(loc="center right")
    # (c) kekekalan massa
    for grid, c, ls in (("cell", W[0], "-"), ("node", W[3], "-")):
        t = np.array([r["t_s"] for r in mc if r["grid"] == grid])
        rd = np.array([r["resid_diskret"] for r in mc if r["grid"] == grid])
        rc = np.array([r["resid_C0L"] for r in mc if r["grid"] == grid])
        ax[2].semilogy(t, np.maximum(np.abs(rd), 1e-18), ls, color=c, lw=0.8,
                       label=f"{grid}: terhadap S₀ diskret")
        ax[2].semilogy(t, np.maximum(np.abs(rc), 1e-18), "--", color=c, lw=1.2,
                       label=f"{grid}: terhadap C₀L")
    ax[2].set(xlabel="t (s)", ylabel="|selisih massa| relatif", ylim=(1e-18, 1e-1),
              title="(c) Kekekalan massa, N = 160, α = 0,40")
    ax[2].legend(loc="center right")
    fig.tight_layout()
    _simpan(fig, "fig2_stabilitas_kekekalan.png")


# ------------------------------------------------------------- Gambar 3
def gambar_konvergensi():
    kg = _csv("konvergensi_grid.csv")
    kd = _csv("konvergensi_dt.csv")
    fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.4), gridspec_kw={"width_ratios": [1.15, 1]})
    spec = [("cell", 0.4, "o-", W[0], r"cell, $\alpha$=0,4"),
            ("cell", 0.25, "s-", W[2], r"cell, $\alpha$=0,25"),
            ("cell", 0.1, "^-", W[4], r"cell, $\alpha$=0,1")]
    for grid, al, mk, c, lab in spec:
        r = [q for q in kg if q["grid"] == grid and abs(q["alpha"] - al) < 1e-12]
        ax[0].loglog(_col(r, "dx_cm"), np.abs(_col(r, "galat_massa")), mk, color=c, ms=3.5,
                     lw=1, label=lab)
    rn = [q for q in kg if q["grid"] == "node"]
    ax[0].loglog(_col(rn, "dx_cm"), np.abs(_col(rn, "galat_massa")), "d--", color=W[3],
                 ms=3.5, lw=1, label="node, dari sisa massa")
    ax[0].loglog(_col(rn, "dx_cm"), np.abs(_col(rn, "galat_fluks")), "x--", color=W[1],
                 ms=4, lw=1, label="node, dari integral fluks")
    e1 = _json("e1_hasil.json")
    if e1:
        ax[0].loglog([_L_dari(kg) / e1["N"]], [abs(e1["galat"])], "*", color="k", ms=9, label=f"E1: N = {e1['N']}")
    _segitiga(ax[0], 6e-3, 3e-8, 2, "kemiringan 2")
    _segitiga(ax[0], 2.5e-4, 3e-2, 1, "kemiringan 1")
    ax[0].set(xlabel="Δx (cm)", ylabel=r"|galat $M/M_\infty$| pada T_obs",
              title="(a) Konvergensi terhadap Δx (α tetap)")
    ax[0].legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=3, frameon=False)
    L = _L_dari(kg)
    for k, N in enumerate(sorted(set(_col(kd, "N")))):
        r = [q for q in kd if q["N"] == N]
        dx = L / N
        ax[1].plot(_col(r, "alpha_diminta"), _col(r, "galat") / dx ** 2, "o-", color=W[k],
                   ms=4, label=f"N = {int(N)}")
    ax[1].axhline(0, color="0.4", lw=0.8)
    ax[1].axvline(0.5, color=W[1], ls=":", lw=1)
    ax[1].text(0.495, 0.0, "batas α = 1/2", color=W[1], ha="right", va="bottom", rotation=90)
    ax[1].set(xlabel=r"$\alpha = D\,\Delta t/\Delta x^2$",
              ylabel=r"galat $/\ \Delta x^2$  (cm$^{-2}$, bertanda)",
              title="(b) Koefisien galat terhadap Δt pada Δx tetap")
    ax[1].legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2, frameon=False)
    fig.tight_layout()
    _simpan(fig, "fig3_konvergensi.png")


def _L_dari(kg):
    return kg[0]["dx_cm"] * kg[0]["N"]


# ------------------------------------------------------------- Gambar 4
def gambar_studi_tebal():
    tb = np.load(os.path.join(P.DATA, "studi_tebal.npz"))
    sens = _csv("sensitivitas.csv")
    jw = _json("ringkasan_jawaban.json")
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.4))
    for k, L in enumerate(tb["L_studi"]):
        ax[0].plot(tb[f"t_{k}"] / 60, tb[f"eks_{k}"], "-", color=W[k % 5], lw=1)
        ax[0].plot(tb[f"t_{k}"][::12] / 60, tb[f"num_{k}"][::12], "o", color=W[k % 5],
                   ms=2.8, label=f"L = {L*10:.1f} mm".replace(".", ","))
    ax[0].axhline(P.TARGET, color="k", ls="--", lw=0.9)
    ax[0].axvline(P.T_OBS / 60, color="0.5", ls=":", lw=0.9)
    ax[0].text(1, P.TARGET + 0.012, f"target {P.TARGET:.2f}")
    ax[0].set(xlabel="t (menit)", ylabel=r"$M(t)/M_\infty$", ylim=(0, 1.02),
              title="(a) Pelepasan untuk lima tebal (garis: eksak)")
    ax[0].legend(loc="lower right", ncol=1)
    Lg, MT = tb["Lgrid"] * 10, tb["MT_eksak"]
    ax[1].plot(Lg, MT, "-", color=W[0], label=r"$M(T_{obs})/M_\infty$ eksak")
    D_ = {r["perubahan"]: r["L_maks_cm"] for r in sens if r["besaran"] == "D"}
    ax[1].axvspan(D_[-0.1] * 10, D_[0.1] * 10, color=W[3], alpha=0.2,
                  label="L_maks untuk D ± 10%")
    ax[1].axhline(P.TARGET, color="k", ls="--", lw=0.9)
    ax[1].plot([jw["L_analitik_cm"] * 10], [P.TARGET], "o", color=W[1], ms=6,
               label=f"L_maks = {jw['L_analitik_cm']*10:.3f} mm".replace(".", ","))
    ax[1].set(xlabel="L (mm)", ylabel=r"$M(T_{obs})/M_\infty$", ylim=(0.3, 1.0),
              title=f"(b) Pelepasan pada T_obs = {P.T_OBS:.0f} s terhadap tebal")
    ax[1].legend(loc="upper right")
    fig.tight_layout()
    _simpan(fig, "fig4_studi_tebal.png")


# ------------------------------------------------------------- Gambar 5
def gambar_e2():
    e2 = _csv("e2_optimasi.csv")
    N = _col(e2, "N")
    fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.3))
    sty = [("python", "Python murni", W[1], "s-"), ("naif", "numpy irisan (naif)", W[3], "^-"),
           ("inplace", "numpy in-place", W[0], "o-")]
    for v, lab, c, mk in sty:
        ax[0].loglog(N, _col(e2, f"{v}_cpu_s"), mk, color=c, ms=3.5, lw=1, label=lab)
    ax[0].set(xlabel="N (jumlah sel)", ylabel="waktu CPU (s)",
              title="(a) Waktu satu eksekusi penuh sampai T_obs")
    ax[0].legend(loc="upper left")
    py, nv, ip = _col(e2, "python_cpu_s"), _col(e2, "naif_cpu_s"), _col(e2, "inplace_cpu_s")
    ax[1].semilogx(N, nv / ip, "^-", color=W[3], ms=3.5, label="naif / in-place")
    ax[1].semilogx(N, py / ip, "s-", color=W[1], ms=3.5, label="Python murni / in-place")
    ax[1].axhline(1, color="0.3", lw=0.9)
    ax[1].set(xlabel="N (jumlah sel)", ylabel="percepatan (kali)",
              title="(b) Percepatan; di bawah 1 berarti lebih lambat")
    ax[1].legend(loc="upper left")
    fig.tight_layout()
    _simpan(fig, "fig5_optimasi.png")


def buat_semua():
    for fn in (gambar_profil_pelepasan, gambar_stabilitas, gambar_konvergensi,
               gambar_studi_tebal, gambar_e2):
        fn()
        print(f"[gambar] {fn.__name__} -> figures/")
