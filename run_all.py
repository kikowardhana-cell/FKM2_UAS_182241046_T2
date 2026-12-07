"""run_all.py -- satu perintah: data + semua gambar utama.

Pemakaian (dari direktori repositori):
    python run_all.py              # semua studi (~1,5 menit) + gambar
    python run_all.py --plot-only  # hanya gambar, dari berkas di data/ (uji E4)
    python run_all.py --e1         # E1: eksekusi besar (> 15 menit), ada checkpoint
    python run_all.py --e1 --N 2000   # uji cepat alur E1 dengan N kecil
    python run_all.py --estimasi   # hanya tulis estimasi beban E1 (lakukan SEBELUM --e1)
    python run_all.py --uji        # lima uji verifikasi cepat (< 5 detik)
"""
import argparse
import platform
import sys
import time

import numpy as np

import params as P


def main():
    ap = argparse.ArgumentParser(description="FKM2 UAS T2: pelepasan obat dari matriks")
    ap.add_argument("--plot-only", action="store_true", help="hanya buat gambar dari data/")
    ap.add_argument("--e1", action="store_true", help="jalankan eksekusi besar E1")
    ap.add_argument("--estimasi", action="store_true", help="tulis estimasi beban E1 saja")
    ap.add_argument("--uji", action="store_true", help="uji verifikasi cepat")
    ap.add_argument("--N", type=int, default=None, help="N untuk E1 (bawaan: params.N_E1)")
    a = ap.parse_args()

    print(f"Python {sys.version.split()[0]} | numpy {np.__version__} | {platform.platform()}")
    print(f"NIM {P.NIM}: D={P.D:.3e} cm2/s, C0={P.C0:g} mg/cm3, T_obs={P.T_OBS:g} s, "
          f"target={P.TARGET:.2f}, seed={P.SEED}")
    t0 = time.perf_counter()
    if a.uji:
        from src import verifikasi
        sys.exit(0 if verifikasi.jalankan_uji() else 1)
    if a.estimasi:
        from src import analisis
        info = analisis.estimasi_e1(a.N)
        print(f"Estimasi E1: {info['nsteps']:.3e} langkah, "
              f"{info['pembaruan_titik']:.3e} pembaruan titik -> "
              f"{info['estimasi_waktu_menit']:.1f} menit (tersimpan di data/e1_estimasi.json)")
        return
    if a.e1:
        from src import analisis
        analisis.jalankan_e1(a.N)
        from src import plot
        plot.buat_semua()
        return
    if not a.plot_only:
        from src import analisis
        analisis.jalankan_semua()
    from src import plot
    plot.buat_semua()
    print(f"Selesai dalam {time.perf_counter()-t0:.1f} s. Lihat figures/ dan data/.")


if __name__ == "__main__":
    main()
