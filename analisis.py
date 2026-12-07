"""analisis.py -- semua studi numerik. Setiap fungsi MENULIS berkas ke data/;
tidak ada gambar dibuat di sini (gambar dibuat oleh plot.py dari data/).

Parameter fisika dan numerik semuanya dari params.py.
"""
import csv
import json
import os
import platform
import sys
import time
import warnings

import numpy as np

import params as P
from src import solver as S


# --------------------------------------------------------------------- utilitas
def _jalur(nama):
    os.makedirs(P.DATA, exist_ok=True)
    return os.path.join(P.DATA, nama)


def _tulis_csv(nama, kolom, baris):
    with open(_jalur(nama), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(kolom)
        w.writerows(baris)


def _simpan_json(nama, obj):
    with open(_jalur(nama), "w") as f:
        json.dump(obj, f, indent=2, ensure_ascii=False)


def _muat_json(nama, default=None):
    p = _jalur(nama)
    if not os.path.exists(p):
        return default
    with open(p) as f:
        return json.load(f)


def L_utama():
    """Tebal batas analitik untuk target pada T_OBS (cm)."""
    return S.L_maks_analitik(P.TARGET, P.T_OBS, P.D)


def kemiringan(x, y):
    """Kemiringan garis lurus log10(y) terhadap log10(x) (kuadrat terkecil)."""
    return float(np.polyfit(np.log10(x), np.log10(y), 1)[0])


# -------------------------------------------------------------- 1. jangkar sqrt(t)
def studi_jangkar_akar_t():
    """Jangkar 1: pelepasan awal vs 4*sqrt(Dt/pi L^2) dan vs versi faktor 2 (Lampiran 2)."""
    L = L_utama()
    r = S.simulasi(L, 640, P.D, P.C0, P.T_OBS, P.ALPHA_AMAN, n_rekam=400)
    t = r["t"]
    m = (t >= 20.0) & (t <= 600.0)           # sqrt(Dt) >> dx dan << L
    t, num = t[m], r["frac_massa"][m]
    eks = S.fraksi_analitik(t, L, P.D)
    f4 = S.fraksi_waktu_awal(t, L, P.D, 4.0)
    f2 = S.fraksi_waktu_awal(t, L, P.D, 2.0)
    _tulis_csv("jangkar_sqrt_t.csv",
               ["t_s", "numerik", "eksak_deret", "jangkar_faktor4", "jangkar_faktor2"],
               zip(t, num, eks, f4, f2))
    ring = {
        "L_cm": L, "N": 640, "rentang_t_s": [float(t[0]), float(t[-1])],
        "kemiringan_loglog_numerik": kemiringan(t, num),
        "rasio_numerik_per_faktor4_rata2": float(np.mean(num / f4)),
        "rasio_numerik_per_faktor4_min": float(np.min(num / f4)),
        "rasio_numerik_per_faktor4_maks": float(np.max(num / f4)),
        "rasio_numerik_per_faktor2_rata2": float(np.mean(num / f2)),
        "selisih_rel_maks_vs_faktor4": float(np.max(np.abs(num / f4 - 1))),
        "selisih_rel_maks_deret_vs_faktor4": float(np.max(np.abs(eks / f4 - 1))),
    }
    _simpan_json("ringkasan_jangkar.json", ring)
    return ring


# ------------------------------------------------------------------ 2. kekekalan
def studi_kekekalan_massa():
    """Jangkar 2: fluks keluar + massa tersisa = massa awal, di setiap titik rekam."""
    L = L_utama()
    baris, ring = [], {}
    for grid in ("cell", "node"):
        r = S.simulasi(L, 160, P.D, P.C0, P.T_OBS, P.ALPHA_AMAN, grid=grid, n_rekam=300)
        for t, a, b in zip(r["t"], r["resid_diskret"], r["resid_C0L"]):
            baris.append((grid, t, a, b))
        ring[grid] = {"maks_abs_resid_diskret": float(np.abs(r["resid_diskret"]).max()),
                      "maks_abs_resid_C0L": float(np.abs(r["resid_C0L"]).max()),
                      "resid_C0L_akhir": float(r["resid_C0L"][-1]),
                      "perkiraan_1_per_N": 1.0 / 160}
    _tulis_csv("kekekalan_massa.csv", ["grid", "t_s", "resid_diskret", "resid_C0L"], baris)
    _simpan_json("ringkasan_kekekalan.json", ring)
    return ring


# ------------------------------------------------------------------ 3. stabilitas
def studi_stabilitas():
    """Eksekusi di dalam batas (alpha=ALPHA_AMAN) dan di luar batas (ALPHA_LANGGAR)."""
    L = L_utama()
    N = 40
    kurva, profil_akhir, ring = {}, {}, {}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        for nama, al in (("aman", P.ALPHA_AMAN), ("langgar", P.ALPHA_LANGGAR)):
            r = S.simulasi(L, N, P.D, P.C0, P.T_OBS, al, n_rekam=300,
                           t_simpan=(P.T_OBS,))
            kurva[nama] = r
            ring[nama] = {"alpha_efektif": r["alpha_eff"], "nsteps": int(r["nsteps"]),
                          "u_min_akhir": float(r["profil"][-1].min()),
                          "u_maks_abs_akhir": float(np.abs(r["profil"][-1]).max()),
                          "frac_massa_akhir": float(r["frac_massa"][-1]),
                          "resid_diskret_maks": float(np.abs(r["resid_diskret"]).max())}
    np.savez(_jalur("stabilitas.npz"), x=kurva["aman"]["x"], L=L,
             t_aman=kurva["aman"]["t"], umaks_aman=kurva["aman"]["umaks"],
             umin_aman=kurva["aman"]["umin"], profil_aman=kurva["aman"]["profil"][-1],
             t_langgar=kurva["langgar"]["t"], umaks_langgar=kurva["langgar"]["umaks"],
             umin_langgar=kurva["langgar"]["umin"],
             profil_langgar=kurva["langgar"]["profil"][-1],
             frac_aman=kurva["aman"]["frac_massa"],
             frac_langgar=kurva["langgar"]["frac_massa"])
    # sapuan alpha
    baris = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        for al in (0.30, 0.45, 0.50, 0.52, 0.55, 0.60):
            r = S.simulasi(L, N, P.D, P.C0, P.T_OBS, al, n_rekam=60)
            baris.append((al, r["alpha_eff"], int(r["nsteps"]), float(r["umin"].min()),
                          float(r["umaks"].max()), float(r["frac_massa"][-1]),
                          float(np.abs(r["resid_diskret"]).max())))
    _tulis_csv("sapuan_alpha.csv",
               ["alpha_diminta", "alpha_efektif", "nsteps", "u_min_sepanjang_waktu",
                "u_maks_abs_sepanjang_waktu", "frac_pada_T", "maks_abs_resid_massa"], baris)
    _simpan_json("ringkasan_stabilitas.json", ring)
    return ring


# ---------------------------------------------------------------- 4. konvergensi
def studi_konvergensi():
    """Galat M/Minf pada T_OBS terhadap penghalusan grid pada alpha tetap.

    Dihitung untuk: cell dengan alpha = ALPHA_STUDI_ALPHA (beberapa nilai) dan
    node dengan alpha = ALPHA_AMAN. Untuk node dicatat dua definisi pelepasan:
    dari sisa massa (frac_massa) dan dari integral fluks batas (frac_fluks).
    Juga tabel galat terhadap alpha (jadi terhadap dt) pada dua nilai N.
    """
    L = L_utama()
    ref = float(S.fraksi_analitik(P.T_OBS, L, P.D)[0])
    kasus = [("cell", al) for al in P.ALPHA_STUDI_ALPHA] + [("node", P.ALPHA_AMAN)]
    baris = []
    for grid, al in kasus:
        for N in P.N_GRID_KONVERGENSI:
            r = S.simulasi(L, N, P.D, P.C0, P.T_OBS, al, grid=grid, n_rekam=2)
            fm, ff = float(r["frac_massa"][-1]), float(r["frac_fluks"][-1])
            baris.append((grid, al, N, L / N, int(r["nsteps"]), r["alpha_eff"], fm, ff,
                          fm - ref, ff - ref, r["waktu_cpu"]))
    _tulis_csv("konvergensi_grid.csv",
               ["grid", "alpha", "N", "dx_cm", "nsteps", "alpha_efektif", "frac_massa",
                "frac_fluks", "galat_massa", "galat_fluks", "cpu_s"], baris)
    ring = {"acuan_eksak": ref, "L_cm": L, "kemiringan": {}}
    for grid, al in kasus:
        sub = [r for r in baris if r[0] == grid and r[1] == al]
        dx = np.array([r[3] for r in sub])
        gm = np.abs([r[8] for r in sub])
        gf = np.abs([r[9] for r in sub])
        ring["kemiringan"][f"{grid}_alpha{al}"] = {
            "massa_4_halus": kemiringan(dx[-4:], gm[-4:]),
            "fluks_4_halus": kemiringan(dx[-4:], gf[-4:])}
    # galat terhadap dt (alpha) pada N tetap
    baris2 = []
    for N in P.N_STUDI_DT:
        for al in P.ALPHA_STUDI_DT:
            r = S.simulasi(L, N, P.D, P.C0, P.T_OBS, al, n_rekam=2)
            baris2.append((N, al, r["alpha_eff"], r["dt"], int(r["nsteps"]),
                           float(r["frac_massa"][-1] - ref)))
    _tulis_csv("konvergensi_dt.csv", ["N", "alpha_diminta", "alpha_efektif", "dt_s",
                                      "nsteps", "galat"], baris2)
    _simpan_json("ringkasan_konvergensi.json", ring)
    return ring


# ------------------------------------------------------------ 5. studi tebal L
def studi_tebal():
    """Kurva pelepasan untuk beberapa L (sumbu yang diubah) dan M(T) terhadap L."""
    N = 200
    data = {"L_studi": np.array(P.L_STUDI)}
    baris = []
    for k, L in enumerate(P.L_STUDI):
        r = S.simulasi(L, N, P.D, P.C0, P.T_OBS, P.ALPHA_AMAN, n_rekam=200)
        data[f"t_{k}"] = r["t"]
        data[f"num_{k}"] = r["frac_massa"]
        data[f"eks_{k}"] = S.fraksi_analitik(r["t"], L, P.D)
        eks_T = float(S.fraksi_analitik(P.T_OBS, L, P.D)[0])
        baris.append((L, float(r["frac_massa"][-1]), eks_T,
                      float(r["frac_massa"][-1]) - eks_T,
                      float(r["frac_massa"][-1]) >= P.TARGET))
    _tulis_csv("studi_tebal.csv", ["L_cm", "M_num_pada_T", "M_eksak_pada_T", "selisih",
                                   "memenuhi_target"], baris)
    Lg = np.linspace(0.10, 0.50, 161)
    data["Lgrid"] = Lg
    data["MT_eksak"] = np.array([S.fraksi_analitik(P.T_OBS, l, P.D)[0] for l in Lg])
    np.savez(_jalur("studi_tebal.npz"), **data)
    return baris


# ------------------------------------------------------------------- 6. profil
def studi_profil():
    """Profil konsentrasi pada tiga waktu, numerik vs eksak, pada L = L_maks."""
    L = L_utama()
    r = S.simulasi(L, 200, P.D, P.C0, P.T_OBS, P.ALPHA_AMAN, t_simpan=tuple(P.T_PROFIL))
    eks = np.array([S.profil_analitik(r["x"], t, L, P.D, P.C0) for t in r["t_profil"]])
    np.savez(_jalur("profil.npz"), x=r["x"], t_profil=r["t_profil"], profil=r["profil"],
             eksak=eks, L=L, C0=P.C0)
    ring = {"galat_maks_per_waktu_mg_cm3": [float(np.abs(r["profil"][k] - eks[k]).max())
                                           for k in range(len(eks))],
            "t_profil_s": [float(t) for t in r["t_profil"]]}
    _simpan_json("ringkasan_profil.json", ring)
    return ring


# ------------------------------------------------------- 7. jawaban utama + galat
def studi_jawaban():
    """L_maks numerik (bisection) untuk beberapa N, grid, dan alpha; sensitivitas D."""
    Lan = L_utama()
    baris = []
    for N in (40, 80, 160, 320, 640):
        row = [N]
        for grid in ("cell", "node"):
            Ln = S.L_maks_numerik(P.TARGET, P.T_OBS, P.D, P.C0, N, P.ALPHA_AMAN, grid=grid,
                                  tol=1e-8)
            row += [Ln, Ln - Lan]
        baris.append(row)
    _tulis_csv("cari_L.csv", ["N", "L_cell_cm", "selisih_cell_cm", "L_node_cm",
                              "selisih_node_cm"], baris)
    # sebaran terhadap alpha (batas galat yang jujur; lihat konvergensi_grid)
    baris_a = []
    for al in P.ALPHA_STUDI_ALPHA:
        Ln = S.L_maks_numerik(P.TARGET, P.T_OBS, P.D, P.C0, P.N_UTAMA, al, grid="cell",
                              tol=1e-8)
        baris_a.append((al, P.N_UTAMA, Ln, Ln - Lan))
    _tulis_csv("cari_L_alpha.csv", ["alpha", "N", "L_cm", "selisih_cm"], baris_a)
    sebaran = max(abs(r[3]) for r in baris_a)
    # sensitivitas D dan target
    sens = []
    for fd in P.FRAKSI_D_SENSITIVITAS:
        sens.append(("D", fd, S.L_maks_analitik(P.TARGET, P.T_OBS, P.D * (1 + fd))))
    for dt_ in (-0.02, 0.0, 0.02):
        sens.append(("target", dt_, S.L_maks_analitik(P.TARGET + dt_, P.T_OBS, P.D)))
    _tulis_csv("sensitivitas.csv", ["besaran", "perubahan", "L_maks_cm"], sens)
    # perturbasi acak kondisi awal (memakai SEED)
    K = P.K_PERTURBASI
    fr = []
    for k in range(K):
        r = S.simulasi(Lan, 160, P.D, P.C0, P.T_OBS, P.ALPHA_AMAN, n_rekam=2,
                       noise=P.NOISE_PERTURBASI, seed=P.SEED + k)
        fr.append(float(r["frac_massa"][-1]))
    fr = np.array(fr)
    r0 = S.simulasi(Lan, 160, P.D, P.C0, P.T_OBS, P.ALPHA_AMAN, n_rekam=2)
    ring = {"L_analitik_cm": Lan, "target": P.TARGET,
            "L_cell_N320_cm": float(baris[3][1]), "galat_cell_N320_cm": float(baris[3][2]),
            "L_cell_N640_cm": float(baris[4][1]), "galat_cell_N640_cm": float(baris[4][2]),
            "L_node_N320_cm": float(baris[3][3]), "galat_node_N320_cm": float(baris[3][4]),
            "sebaran_alpha_N320_cm": float(sebaran),
            "perturbasi_K": K, "perturbasi_noise_rel": P.NOISE_PERTURBASI,
            "seed_awal": P.SEED,
            "perturbasi_rata2": float(fr.mean()), "perturbasi_std": float(fr.std(ddof=1)),
            "perturbasi_galat_rata2": float(fr.std(ddof=1) / np.sqrt(K)),
            "tanpa_perturbasi": float(r0["frac_massa"][-1])}
    _simpan_json("ringkasan_jawaban.json", ring)
    return ring


# ------------------------------------------------------------- 8. E2 optimasi
def studi_e2():
    """Waktu tiga varian langkah (python, naif, in-place) dan jumlah operasinya."""
    L = L_utama()
    baris = []
    for N in (10, 20, 40, 80, 160, 320, 640, 1280):
        row = [N]
        for v in ("python", "naif", "inplace"):
            if v == "python" and N > 640:
                row += [np.nan, 0, np.nan]
                continue
            ulang = 3 if N <= 160 else 1
            ts = []
            for _ in range(ulang):
                r = S.simulasi(L, N, P.D, P.C0, P.T_OBS, P.ALPHA_AMAN, varian=v, n_rekam=2)
                ts.append(r["waktu_cpu"])
            upd = int(r["nsteps"]) * int(r["M"])
            row += [min(ts), upd, upd * S.FLOP_PER_TITIK[v]]
        baris.append(row)
    kol = ["N"]
    for v in ("python", "naif", "inplace"):
        kol += [f"{v}_cpu_s", f"{v}_pembaruan_titik", f"{v}_flop"]
    _tulis_csv("e2_optimasi.csv", kol, baris)
    A = np.array(baris, dtype=float)
    def daftar(v):
        """larik -> list; NaN (varian dilewati) menjadi None agar JSON valid."""
        return [None if np.isnan(x) else float(x) for x in v]
    ring = {"N": daftar(A[:, 0]),
            "percepatan_inplace_vs_naif": daftar(A[:, 4] / A[:, 7]),
            "percepatan_inplace_vs_python": daftar(A[:, 1] / A[:, 7]),
            "percepatan_naif_vs_python": daftar(A[:, 1] / A[:, 4]),
            "flop_python": daftar(A[:, 3]), "flop_inplace": daftar(A[:, 9])}
    _simpan_json("ringkasan_e2.json", ring)
    return ring


# ------------------------------------------------------------------- 9. E1
def kalibrasi_biaya(Ms=(200, 2000, 10000), k=20000):
    """Ukur waktu per langkah varian in-place pada beberapa ukuran, lalu fit
    waktu_per_langkah = c0 + c1*M (detik). Dipakai untuk memperkirakan beban E1."""
    L = L_utama()
    xs, ys = [], []
    for M in Ms:
        dx = L / M
        a = P.ALPHA_AMAN
        u = np.full(M + 2, P.C0)
        u[0] = u[-1] = 0.0
        S._maju_inplace(u, a, -1.0, 1.0, 200)          # pemanasan
        t0 = time.perf_counter()
        S._maju_inplace(u, a, -1.0, 1.0, k)
        ys.append((time.perf_counter() - t0) / k)
        xs.append(M)
    c1, c0 = np.polyfit(xs, ys, 1)
    return float(c0), float(c1)


def estimasi_e1(N=None):
    """Tulis estimasi beban E1 SEBELUM eksekusi ke data/e1_estimasi.json."""
    N = N or P.N_E1
    L = L_utama()
    dx, dt, ns, a = S.atur_langkah(L, N, P.D, P.T_OBS, P.ALPHA_AMAN)
    c0, c1 = kalibrasi_biaya()
    est = ns * (c0 + c1 * N)
    info = {"N": N, "L_cm": L, "nsteps": int(ns), "dt_s": dt, "alpha": a,
            "pembaruan_titik": int(ns) * N, "flop": int(ns) * N * S.FLOP_PER_TITIK["inplace"],
            "c0_s_per_langkah": c0, "c1_s_per_titik_per_langkah": c1,
            "estimasi_waktu_s": est, "estimasi_waktu_menit": est / 60.0,
            "waktu_pembuatan_estimasi": time.strftime("%Y-%m-%d %H:%M:%S"),
            "mesin": platform.platform(), "prosesor": platform.processor(),
            "python": sys.version.split()[0], "numpy": np.__version__}
    _simpan_json("e1_estimasi.json", info)
    return info


def jalankan_e1(N=None, potongan=2_000_000, ulang_estimasi=False):
    """E1: satu eksekusi besar (grid cell, N halus) dengan checkpoint.

    Urutan: (1) tulis estimasi, (2) jalankan, (3) tulis hasil + selisih.
    Bila terhenti, jalankan ulang perintah yang sama: kelanjutan dibaca dari
    data/e1_ckpt.npz. Hasil: data/e1_hasil.json.
    """
    N = N or P.N_E1
    est = _muat_json("e1_estimasi.json")
    if est is None or est.get("N") != N or ulang_estimasi:
        est = estimasi_e1(N)
        print(f"[E1] estimasi dibuat: {est['nsteps']:.3e} langkah, "
              f"{est['pembaruan_titik']:.3e} pembaruan titik, "
              f"perkiraan {est['estimasi_waktu_menit']:.1f} menit")
    else:
        print(f"[E1] memakai estimasi tersimpan: {est['estimasi_waktu_menit']:.1f} menit "
              f"(dibuat {est['waktu_pembuatan_estimasi']})")
    L = L_utama()
    dx, dt, ns, a = S.atur_langkah(L, N, P.D, P.T_OBS, P.ALPHA_AMAN)
    kf = a * dx * 2.0
    ck = _jalur("e1_ckpt.npz")
    if os.path.exists(ck):
        z = np.load(ck)
        u, step, rel, terpakai = z["u"].copy(), int(z["step"]), float(z["rel"]), \
            float(z["terpakai"])
        print(f"[E1] melanjutkan dari langkah {step}/{ns}")
    else:
        u = np.full(N + 2, P.C0)
        u[0] = u[-1] = 0.0
        step, rel, terpakai = 0, 0.0, 0.0
    while step < ns:
        k = min(potongan, ns - step)
        t0 = time.perf_counter()
        u, r = S._maju_inplace(u, a, -1.0, kf, k)
        terpakai += time.perf_counter() - t0
        rel += r
        step += k
        np.savez(ck, u=u, step=step, rel=rel, terpakai=terpakai)
        print(f"[E1] {step}/{ns} langkah ({100*step/ns:.1f}%), "
              f"terpakai {terpakai/60:.1f} menit", flush=True)
    Mtot = P.C0 * L
    Sm = dx * u[1:-1].sum()
    ref = float(S.fraksi_analitik(P.T_OBS, L, P.D)[0])
    f = 1.0 - Sm / Mtot
    hasil = {"N": N, "nsteps": int(ns), "waktu_terukur_s": terpakai,
             "waktu_terukur_menit": terpakai / 60.0,
             "estimasi_waktu_s": est["estimasi_waktu_s"],
             "selisih_persen": 100.0 * (terpakai - est["estimasi_waktu_s"]) /
                               est["estimasi_waktu_s"],
             "frac_massa": f, "frac_fluks": rel / Mtot, "acuan_eksak": ref,
             "galat": f - ref, "resid_C0L": (rel + Sm - Mtot) / Mtot,
             "mesin": platform.platform(), "prosesor": platform.processor(),
             "python": sys.version.split()[0], "numpy": np.__version__}
    _simpan_json("e1_hasil.json", hasil)
    os.remove(ck)
    print(f"[E1] selesai: {terpakai/60:.1f} menit; galat = {hasil['galat']:.3e}")
    return hasil


def jalankan_semua():
    """Semua studi selain E1 (E1 dijalankan terpisah: python run_all.py --e1)."""
    langkah = [("jangkar sqrt(t)", studi_jangkar_akar_t),
               ("kekekalan massa", studi_kekekalan_massa),
               ("stabilitas", studi_stabilitas),
               ("konvergensi", studi_konvergensi),
               ("studi tebal L", studi_tebal),
               ("profil", studi_profil),
               ("jawaban + sensitivitas", studi_jawaban),
               ("E2 optimasi", studi_e2)]
    for nama, fn in langkah:
        t0 = time.perf_counter()
        fn()
        print(f"[data] {nama:<24s} selesai dalam {time.perf_counter()-t0:6.1f} s", flush=True)
