# Logbook — FKM2 UAS T2 (Thomas Aquino Brilliant Aryawardhana, 182241046)

> Catatan: berkas ini berisi KERANGKA. Isi bagian bertanda [ISI] dengan pengalaman Anda
> sendiri. Log AI yang tidak berasal dari pengalaman nyata dianggap pelanggaran akademik.

## A. Catatan harian singkat (format bebas)

| Tanggal | Jam kerja | Yang dikerjakan | Yang lebih lama dari dugaan |
|---|---|---|---|
| [ISI] | [ISI] | [ISI] | [ISI] |

## B. Pernyataan penggunaan AI

Alat: Claude (Anthropic). Dipakai untuk: kerangka kode `src/`, penulisan draf laporan, dan
menjalankan studi numerik di lingkungan pengembangan. [ISI: tulis bagian mana yang Anda
tulis ulang atau ubah sendiri, dan bagaimana Anda memeriksanya.]

## C. Log diskusi AI (minimal 10 entri; format [P] / [AI] / [V])

Tiga entri di bawah adalah DRAF dari temuan nyata pada kode ini. Jalankan perintahnya sendiri,
lalu tulis [V] dengan kata-kata dan hasil Anda. Entri tanpa [V] hasil Anda sendiri tidak dihitung.

### Entri 1 — kode berjalan tanpa error tetapi hasilnya menyesatkan (topik wajib 1)
* [P] [ISI: pertanyaan Anda]
* [AI] Skema node dari Lampiran 2 berjalan tanpa error dan memberi M/M∞ yang tampak wajar.
* [V] [ISI] Jalankan `python run_all.py` lalu buka `data/kekekalan_massa.csv`. Cek kolom
  `resid_C0L` untuk `grid=node`: apakah bernilai 1/N = 0,00625 (N = 160)? Bandingkan dengan
  kolom `resid_diskret` (≈ 1e-16). Apa yang Anda ubah akibatnya?

### Entri 2 — angka yang jawaban AI-nya beda dengan eksekusi (topik wajib 2)
* [P] [ISI]
* [AI] Jangkar √t pada Lampiran 2: M/M∞ = 2√(Dt/(πL²)).
* [V] [ISI] Buka `data/ringkasan_jangkar.json`: rasio numerik/faktor 2 dan numerik/faktor 4.
  Turunkan sendiri faktor untuk slab dua sisi (tiap sisi melepas 2C₀√(Dt/π) per satuan luas).
  Siapa yang keliru, dan apa yang Anda tulis di laporan?

### Entri 3 — klaim umum yang ditelusuri ke buku ajar (topik wajib 3)
* [P] [ISI]
* [AI] "Selama α ≤ 1/2 skema eksplisit stabil, jadi hasilnya akurat."
* [V] [ISI] Baca Bab 8 h. 77–80 (Persamaan 8.9), lalu lihat `data/konvergensi_dt.csv`: pada N = 80,
  galat α = 0,5 vs α = 0,4. Apa bedanya "stabil" dan "akurat"?

### Entri 4–10
* [ISI]
