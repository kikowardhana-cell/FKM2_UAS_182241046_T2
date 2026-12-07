"""params.py -- SEMUA parameter simulasi T2 (pelepasan obat dari matriks).

Tidak ada parameter fisika atau numerik yang boleh ditulis di tempat lain
(Bab 13.5, h. 145). Nilai turunan NIM dihitung di sini dari aturan Lampiran 2.

Satuan: panjang cm, waktu s, konsentrasi mg/cm^3, koefisien difusi cm^2/s.
"""
import os

# ------------------------------------------------------------------ identitas
NAMA = "Thomas Aquino Brilliant Aryawardhana"
NIM = "182241046"

# ------------------------------------------------- turunan NIM (Lampiran 2, T2)
_abc = NIM[-3:]                    # tiga digit terakhir -> "046"
A_DIGIT = int(_abc[0])             # a = 0
B_DIGIT = int(_abc[1])             # b = 4
C_DIGIT = int(_abc[2])             # c = 6
AB = int(NIM[-2:])                 # "ab = 2 digit terakhir" menurut Lampiran 2 -> 46

D = 1.0e-6 * (1 + 0.01 * AB)                   # cm^2/s  -> 1.46e-6
C0 = 100.0 + C_DIGIT                           # mg/cm^3 -> 106
T_OBS = 3600.0 * (1 + 0.05 * (A_DIGIT % 9))    # s       -> 3600
TARGET = 0.60 + 0.01 * (B_DIGIT % 5)           # M/Minf  -> 0.64
SEED = int(_abc)                               # 46 (hanya dipakai uji perturbasi acak)

# ------------------------------------------------------------ pilihan numerik
ALPHA_AMAN = 0.4          # alpha = D dt/dx^2 yang dipakai (batas stabil 0.5)
ALPHA_LANGGAR = 0.6       # eksekusi pembanding yang SENGAJA melanggar batas
N_UTAMA = 320             # jumlah sel untuk jawaban utama
N_GRID_KONVERGENSI = [10, 20, 40, 80, 160, 320, 640, 1280]
ALPHA_STUDI_ALPHA = [0.4, 0.25, 0.1]    # alpha untuk studi konvergensi grid (cell)
ALPHA_STUDI_DT = [0.5, 0.4, 0.25, 0.1]  # tabel galat terhadap dt pada N tetap
N_STUDI_DT = [80, 320]
K_PERTURBASI = 200        # jumlah realisasi acak (uji perturbasi kondisi awal)
NOISE_PERTURBASI = 0.05   # simpangan relatif acak konsentrasi awal per sel

L_STUDI = [0.15, 0.20, 0.25, 0.30, 0.40]   # cm, sumbu yang diubah (studi parameter)
T_PROFIL = [300.0, 900.0, 3600.0]          # s, tiga waktu untuk profil konsentrasi
FRAKSI_D_SENSITIVITAS = [-0.10, 0.0, 0.10]

# E1 (eksekusi besar). N_E1 dipilih agar waktu > 15 menit di laptop biasa
N_E1 = 20000

# ------------------------------------------------------------------- direktori
ROOT = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(ROOT, "data")
FIG = os.path.join(ROOT, "figures")
