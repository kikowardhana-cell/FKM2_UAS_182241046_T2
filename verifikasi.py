"""verifikasi.py -- uji verifikasi cepat (< 5 detik). Jalankan SEBELUM membaca hasil fisika:
    python run_all.py --uji
Lima uji; semuanya harus LULUS. Kode yang berjalan tanpa error belum tentu valid.
"""
import warnings

import numpy as np

import params as P
from src import solver as S


def jalankan_uji():
    """Menjalankan lima uji dan mencetak LULUS/GAGAL. Mengembalikan True bila semua lulus."""
    L = S.L_maks_analitik(P.TARGET, P.T_OBS, P.D)
    hasil = []

    # 1. kekekalan massa diskret (fluks keluar + massa tersisa = massa awal)
    r = S.simulasi(L, 160, P.D, P.C0, P.T_OBS, P.ALPHA_AMAN, n_rekam=100)
    e = float(np.abs(r["resid_diskret"]).max())
    hasil.append(("kekekalan massa diskret < 1e-12", e < 1e-12, f"{e:.2e}"))

    # 2. jangkar sqrt(t) dengan faktor 4 (slab dua sisi) pada 20 s <= t <= 600 s
    r = S.simulasi(L, 320, P.D, P.C0, P.T_OBS, P.ALPHA_AMAN, n_rekam=300)
    m = (r["t"] >= 20) & (r["t"] <= 600)
    rasio = r["frac_massa"][m] / S.fraksi_waktu_awal(r["t"][m], L, P.D, 4.0)
    e = float(np.abs(rasio - 1).max())
    hasil.append(("jangkar sqrt(t) faktor 4: |rasio-1| < 1e-3", e < 1e-3, f"{e:.2e}"))

    # 3. kecocokan dengan deret eksak pada T_obs
    e = abs(float(r["frac_massa"][-1]) - float(S.fraksi_analitik(P.T_OBS, L, P.D)[0]))
    hasil.append(("galat terhadap deret eksak < 1e-5 (N=320)", e < 1e-5, f"{e:.2e}"))

    # 4. orde konvergensi: galat turun ~4x bila N dilipatduakan (alpha=0.25)
    ref = float(S.fraksi_analitik(P.T_OBS, L, P.D)[0])
    g = [abs(S.fraksi_pada_T(L, N, P.D, P.C0, P.T_OBS, 0.25) - ref) for N in (80, 160)]
    rs = g[0] / g[1]
    hasil.append(("rasio galat N=80/N=160 pada kisaran 3.8-4.2", 3.8 < rs < 4.2, f"{rs:.3f}"))

    # 5. pelanggaran alpha > 1/2 harus memicu peringatan
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        S.atur_langkah(L, 40, P.D, P.T_OBS, 0.6)
    hasil.append(("peringatan alpha > 1/2 muncul", any(issubclass(x.category, RuntimeWarning)
                                                       for x in w), "-"))

    semua = True
    for nama, ok, nilai in hasil:
        print(f"  [{'LULUS' if ok else 'GAGAL'}] {nama}   (nilai: {nilai})")
        semua &= bool(ok)
    print("Semua uji lulus." if semua else "ADA UJI GAGAL -- jangan percaya hasil simulasi.")
    return semua
