# Referans genomla eğitilen kromatin modelleri pangenomu görebiliyor mu?

**Ada Günay Yıldız** ([@adagunay](https://github.com/adagunay); Moleküler Biyoloji ve Genetik) · **Serdar Ulaş Budak** ([@ulasbudak](https://github.com/ulasbudak); Bilgisayar Mühendisliği) — Yıldız Teknik Üniversitesi

Diziden kromatin erişilebilirliği tahmin eden derin öğrenme modelleri yalnızca referans genomla (GRCh38) eğitiliyor.
Bu çalışma, böyle bir modeli (ChromBPNet, GM12878 ATAC-seq) İnsan Pangenomu Referans Konsorsiyumu'nun (HPRC sürüm 2)
haplotip derlemelerindeki **referansta bulunmayan** dizilerde sınıyor ve tahminlerini aynı bireylerin tek molekül
Fiber-seq ölçümüyle karşılaştırıyor.

> **Durum: ara analiz (4 birey).** Ön kayda göre bağlayıcı analiz 10 bireyle yapılacaktır. Buradaki sonuçlar
> betimleyicidir; danışman onayından ve dış değerlendirmeden geçmemiştir.

- **Afiş (A0):** [`poster/afis-v1.0.2.pdf`](poster/afis-v1.0.2.pdf)
- **Sunum rehberi:** [`poster/sunum-rehberi.pdf`](poster/sunum-rehberi.pdf)
- **Ön kayıt:** [`docs/on-kayit.md`](docs/on-kayit.md) (etiket `prereg-v1`, hiçbir model skoru üretilmeden önce)
- **Sapma günlüğü:** [`docs/sapmalar.md`](docs/sapmalar.md) · **İç inceleme:** [`docs/inceleme-bulgulari.md`](docs/inceleme-bulgulari.md) · **Rakip taraması:** [`docs/kapilma-log.md`](docs/kapilma-log.md)

## Bulgular (ara analiz)

| | Açık / kapalı | ChromBPNet AUROC [%95 GA] |
|---|---|---|
| Referans içi kontrol | 795 / 3.000 | 0,93 [0,92; 0,94] |
| A: GRCh38'de eşleşme yok ya da < %80 özdeş | 69 / 188 | 0,73 [0,65; 0,80] |
| B: %80–95 özdeş | 14 / 56 | 0,58 [0,37; 0,80] |
| C: > %95 özdeş | 37 / 236 | 0,68 [0,57; 0,78] |

1. Model referans dışı elemanlarda toplamda daha düşük başarı gösteriyor, ama düşüş her dizi türünde görülmüyor:
   LINE, SINE ve LTR kökenli eklemelerde başarı kontrolle aynı (0,92'ye karşı 0,93); düşüş satellit, basit tekrar,
   SVA ve tekrar dışı dizilerde toplanıyor (0,52).
2. Farkın bir bölümü etiket gürültüsüyle açıklanabilir: yalnızca güçlü açık etiketlerle fark −0,07'ye iniyor.
3. Özdeşlik azaldıkça başarının düştüğü (H1) gösterilemedi; dışlanamadı da.
4. Ezber testinde (H1b) model, uyuşmayan çiftlerin 19/21'inde referans paraloğunun etiketini veriyor (p < 0,001).
   Bu, ezberi kanıtlamıyor: dizi özdeşliği, aile düzeyinde öğrenme ve zayıf açık etiketler aynı tabloyu üretir.
5. Referans dışında tek başına GC oranı iki modelden de iyi ayırıyor; nedeni bilinmiyor.

Sayıların tamamı: [`results/afis-4birey/`](results/afis-4birey/). Yorumların sınırları için afişin "Sınırlar" bölümüne ve
iç inceleme belgesine bakın.

## Depo yapısı

| Yol | İçerik |
|---|---|
| `scripts/00–03` | Veri: kova listesi, hizalama blokları, referans dışı eklemeler, Fiber-seq etiket istatistikleri |
| `scripts/04–06` | Etiketli veri seti, model pencereleri, megablast ile paralog araması ve benzerlik katmanları |
| `scripts/07–09` | Kurulum kontrolü, ChromBPNet ve 6-mer skorları, ön kayıtlı analiz ve şekiller |
| `scripts/11–13` | Keşifsel motif taraması, sağlamlık ve inceleme sonrası ek analizler (ön kayıtta yok) |
| `scripts/10, 14` | Afiş ve sunum rehberi üreticileri (sayılar `results/*.json` dosyalarından okunur) |
| `docs/` | Ön kayıt, sapma günlüğü, iç inceleme, rakip taraması |
| `results/` | Ölçümler (JSON), şekiller ve birim düzeyinde tablolar |

Ham veri (`data/`) depoda yoktur; betikler açık kaynaklardan indirir (birey başına ≈ 8 GB).

## Yeniden üretme

Windows, Python 3.11 (`uv`), BLAST+ 2.17 (`tools/` altında) ile çalıştırıldı; GPU gerekmez.

```bash
uv venv --python 3.11 .venv
uv pip install --python .venv/Scripts/python.exe "numpy==1.26.4" "pandas==2.2.3" "tensorflow==2.15.1" \
    "scikit-learn<1.7" scipy statsmodels matplotlib pybigtools pyfaidx joblib segno
python scripts/00_list_bucket.py data/bucket_listing.tsv      # kova listesi
python scripts/07_setup_check.py                              # model + 6-mer baseline (yalnızca GRCh38)
bash scripts/run_main.sh                                      # 10 birey: indirme → etiket → analiz → afiş
```

Ayrıca gerekir: GRCh38 birincil montajı ve BLAST veritabanı (`data/ref/`), ChromBPNet modeli
(`kundajelab/encode-chrombpnet-ATAC-ENCSR637XSC-ENCSR389HIH`, fold 0, `data/model/`), ENCODE GM12878 ATAC tepeleri
(ENCFF748UZH), HPRC derleme dizini (`data/asm_index.csv`) ve UCSC `genomicSuperDups`.

## Veri ve model kaynakları

- HPRC sürüm 2 epigenom verisi: `s3://hprc-epigenome` (AWS Open Data) · HPRC derlemeleri: `s3://human-pangenomics`
- ChromBPNet: Pampari ve ark. 2024 (bioRxiv 10.1101/2024.12.25.630221); ENCODE ENCSR637XSC
- FIRE / Fiber-seq: Vollger ve ark. 2024 (bioRxiv 10.1101/2024.06.14.599122)
- Homoloji sızıntısı kavramı: Rafi ve ark., hashFrag (bioRxiv 10.1101/2025.01.22.634321)

Afişteki kurum ve kulüp logoları ilgili kurumlara aittir; yalnızca afişte kullanılmak üzere eklenmiştir.

## Lisans

- **Kod** (`scripts/`): [MIT](LICENSE)
- **Belgeler, afiş, şekiller ve sonuçlar:** [CC BY 4.0](LICENSE-CONTENT.md)
- Logolar ile üçüncü taraf veri ve modeller kapsam dışıdır; ayrıntı `LICENSE-CONTENT.md` dosyasında.
