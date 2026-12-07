# FKM2_UAS_182241046_T2 — Pelepasan obat dari matriks (difusi 1D, beda hingga eksplisit)

Mata kuliah Fisika Komputasi 2, UAS proyek simulasi individu, tema **T2**.
Thomas Aquino Brilliant Aryawardhana, NIM 182241046.

**Pertanyaan.** Pada tebal lapisan berapa pelepasan kumulatif M(T_obs)/M∞ masih ≥ 0,64
pada T_obs = 3600 s? (D = 1,46×10⁻⁶ cm²/s, C₀ = 106 mg/cm³, kedua sisi slab terbuka.)

## Menjalankan (satu perintah)

```bash
pip install -r requirements.txt
python run_all.py
```

Waktu: sekitar 1–2 menit di laptop biasa (tanpa E1). Hasilnya:

* `data/` — semua hasil simulasi (CSV, NPZ, JSON ringkasan).
* `figures/` — lima gambar utama, **dibuat dari `data/`**, bukan dari variabel sesi:
  `fig1_profil_pelepasan.png`, `fig2_stabilitas_kekekalan.png`, `fig3_konvergensi.png`,
  `fig4_studi_tebal.png`, `fig5_optimasi.png`.

Pemeriksaan lain:

| Perintah | Fungsi |
|---|---|
| `python run_all.py --uji` | lima uji verifikasi cepat (< 5 detik), semua harus LULUS |
| `python run_all.py --plot-only` | hanya membuat gambar dari `data/` (uji E4: hapus `figures/` lalu jalankan) |
| `python run_all.py --estimasi` | tulis estimasi beban E1 ke `data/e1_estimasi.json` **sebelum** E1 dijalankan |
| `python run_all.py --e1` | E1: eksekusi besar N = 20000 (≈ 8,2×10⁷ langkah, > 15 menit), dengan checkpoint |

E1 aman diputus: jalankan perintah yang sama lagi dan kelanjutan dibaca dari `data/e1_ckpt.npz`.
Hasil E1 ditulis ke `data/e1_hasil.json` (estimasi, waktu terukur, selisih, galat) dan titiknya
otomatis muncul pada `fig3_konvergensi.png`.

## Seed dan reprodusibilitas

* `SEED = 46` (tiga digit terakhir NIM = 046), ditetapkan di `params.py`.
* Solver bersifat deterministik. Seed hanya dipakai pada uji perturbasi acak kondisi awal
  (`studi_jawaban`, `K = 200` realisasi dengan seed 46, 47, …, 245).
* Versi pustaka yang dipakai: Python 3.12.3, numpy 2.5.4, matplotlib 3.11.2 (lihat `requirements.txt`).

## Struktur

```
params.py            semua parameter (fisika, numerik, nilai turunan NIM, seed)
run_all.py           titik masuk tunggal
src/solver.py        skema eksplisit (3 varian langkah, 2 penempatan grid), solusi analitik
src/analisis.py      semua studi -> data/ ; E1 (estimasi + eksekusi + checkpoint) ; E2
src/plot.py          semua gambar, hanya membaca data/
src/verifikasi.py    uji verifikasi cepat
data/  figures/      keluaran
logbook.md           catatan kerja dan log AI
```

## Dua penempatan grid

* `grid="node"`: titik di x = iΔx, u₀ = u_N = 0 sejak n = 0 (seperti Lampiran 2).
* `grid="cell"`: titik di pusat sel, batas dipenuhi dengan titik hantu u₀ = −u₁. Stensil interior
  sama (Persamaan 8.7). Ini solver utama, karena massa awalnya persis C₀L.

Perbedaan keduanya dibahas pada bagian 4 laporan.
