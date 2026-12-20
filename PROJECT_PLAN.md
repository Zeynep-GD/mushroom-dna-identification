# Mushroom DNA Identification — Ortak Proje Planı ve Ajan Çalışma Sözleşmesi

**Ders:** CENG461 Bioinformatics | **Grup:** 23 | **Ekip:** Zeynep Gerçekdoğan, Duhan Demir  
**Teslim hedefi:** 25 Aralık 2026 (ekip tarafından belirtilen tarih) | **İç bitirme hedefi:** 23 Aralık 2026  
**Durum:** v1.24 — 20 Aralık 2026. **P17-R rapor düzeltmeleri tamamlandı, ekip onayı bekleniyor.** Öğretim elemanının adı, Duhan'ın kendi bilgisayarındaki kurulum kontrolü ve NW kısmi sorgu politikası görüşmesi açık. P18 başlatılmadı.
**Repository:** `mushroom-dna-identification` | **Git aracı:** GitHub Desktop. “Mushroom DNA Identification” açıklayıcı kısa başlıktır; yeni bir ürün adı kullanılmaz.

> Bu dosya projenin tek ortak teknik referansıdır. Her ajan, herhangi bir görevde kod yazmadan önce bu dosyayı ve ilgili mevcut kodu okumalıdır. Ortak sözleşmeler ancak iki ekip üyesinin onayıyla değiştirilir.

## 0. Güncel durum ve hızlı başlangıç (20 Aralık 2026)

- **Aktif yayın:** 5 türden 70 örnek (34 yenilebilir, 36 zehirli), 32 farklı ITS dizesi ve 31 atanmış haplotip grubu. QB044644.1 yalnızca ham arşivde, kalite kontrol kaydında, tanısal uzak sorguda ve tarihsel deneylerde korunur. Güncel matrisler, ağaç ve iki benchmark izi Bölüm 23'te açıklanır.
- **Yayın doğrulaması:** Temiz Windows kurulumunda iki dış araçla 168 test geçti. Çevrimdışı veri yayını 11 dosyada Git ile bayt düzeyinde eşleşti. Duhan kurulum ve demo adımlarını P16 rehberinden izleyebilir. [P16 doğrulama ve kurulum rehberi](docs/integration_and_final_testing.md)
- **Akademik rapor:** İngilizce Word ve PDF sürümleri ekip incelemesine hazır. README kurulum, demo, test ve yeniden üretim adımlarını bir araya getirir. [Rapor (PDF)](docs/report/CENG461_Term_Project_Report.pdf) · [Düzenlenebilir rapor (Word)](docs/report/CENG461_Term_Project_Report.docx)
- **Görev paylaşımı:** P05 Zeynep, P12 Duhan. P06–P08, P11–P13 ve yerel BLAST+ adaptörünün mevcut sözleşmeleri korundu. [Entegrasyon rehberi](docs/integration_guide.md)
- P02, P02-R ve P02-R2 ön elemelerinde sırasıyla 42 kayıttan 23, 90 kayıttan 24 ve 78 yeni kayıttan 21 geçiş kaydedildi. Nihai kalite kontrolü ve bağımsız örnek sayıları Bölüm 18.2'de bulunur.
- Önceki kanıtlar Bölüm 12, 14 ve 15'te, Duhan'ın başlangıç rehberi Bölüm 13'te, doğrulanmış P03 ve P04 sonuçları Bölüm 16 ve 17'de bulunur.

## 1. Amaç ve kapsam

**Resmî başlık:** Comparative DNA Sequence Analysis and Molecular Identification of Edible and Poisonous Mushrooms.

Mantarların ITS DNA dizilerini toplamak, Needleman–Wunsch (NW) ve Smith–Waterman (SW) ile hizalamak, genetik benzerlik/uzaklık ilişkilerini analiz etmek ve yüklenen DNA dizisinin referans türler arasındaki en yakın eşleşmelerini bulmak. Sonuçlar interaktif Streamlit arayüzünde gösterilir ve etiketli dizilerle değerlendirilir.

- Sistem tür tanımlama amaçlıdır; zehirlilik tahmini veya tüketim güvenliği kararı vermez. Arayüz ve raporda bu sınırlama belirtilir.
- Zorunlu kapsam: gerçek ITS verisi, kendi NW/SW uygulamalarımız, referans tabanlı tanımlama, benzerlik matrisi, uzaklık tabanlı ağaç, Accuracy/Precision/Recall/F1, deneyler ve interaktif arayüz.
- Yapay zekâ eğitimi, GPU, ayrı frontend/backend, SQL, sunucu ve bulut dağıtımı kapsam dışıdır. Bunlar ekipçe önerilen kapsam kararlarıdır, hocanın yasakları değildir.
- Kaynaklar: `CENG461_project_topics_2026_2027fall (1).xlsx`, Group-23, D68:G68; `CENG461_Term_Project_Guidelines_Final.pdf`.
- Hoca: en az 12 sayfa teknik rapor, çalışan uygulama ve anlamlı deneyler, kaynakların ve özgün katkının belirtilmesi, en az 10 dk sunum (canlı demo dahil) + 5 dk soru-cevap, kaynak kod/çalıştırma talimatları/veri veya bağlantıları. İki üye de geliştirme ve değerlendirmeye katılmalı. Yalnızca hazır kod çalıştırmak yeterli değildir. Sunum tarihi/saati ayrıca teyit edilir.

## 2. Teknik kararlar

| Bileşen | Ortak seçim |
|---|---|
| Dil ve ortam | Python 3.12, VS Code, Windows, `.venv` |
| Biyoinformatik | Biopython (FASTA, Entrez, doğrulama, Bio.Phylo) |
| Algoritmalar | Python + NumPy ile kendi dinamik programlama ve traceback kodumuz |
| Doğrulanan dış araçlar | Yerel arama için NCBI BLAST+ 2.17.0+, çoklu hizalama için MAFFT 7.526 |
| Veri | Pandas, FASTA, CSV |
| Grafikler | Matplotlib, Seaborn |
| Metrikler | scikit-learn |
| Arayüz | Streamlit (tek uygulama) |
| Test | pytest |
| Sürüm kontrolü | GitHub Desktop; main, zeynep, duhan |
| Dil standardı | İngilizce dosya/fonksiyon/değişken adları, UI ve README; İngilizce rapor önerisi, hoca dil şartı belirtmemiştir. Plan Türkçe. |

`requirements.txt` temiz Windows x64 ve Python 3.12.10 ortamında doğrulanan sekiz doğrudan bağımlılığın sürümlerini sabitler. Duhan bu sürümün kurulumunu kendi bilgisayarında doğrulayacak. Yeni bağımlılık ortak onay gerektirir. Biopython hızlandırılmış hizalaması kullanılacaksa deneylerde uygulama türü açıkça belirtilir. Kendi algoritmalarımızın testleri ve demosu korunur.

**Windows araç kurulumu.** NCBI'nin Windows x64 arşivi `blastn.exe`, `makeblastdb.exe` ve `blastdbcmd.exe` sağlar. Resmî MAFFT arşivindeki `mafft.bat` başlatıcısı hizalamayı çalıştırır. P16 her iki aracın boşluk içeren kurulum ve çalışma yollarında çalıştığını doğruladı. [Tam kurulum ve test komutları](docs/integration_and_final_testing.md#duhans-verification-checklist)

## 3. Veri planı

- Ana kaynak: NCBI GenBank ([Nucleotide](https://www.ncbi.nlm.nih.gov/nuccore/)); öncelik güvenilir/voucher bilgili tam ITS kayıtları. Destekleyici kaynak: [UNITE](https://unite.ut.ee/). İki kaynak, tek bir ortak veri koleksiyonuna birleştirilir. UNITE'dan alınan kayıtlar ve/veya doğrulamalar ayrı izlenir; aynı kayıt iki kere sayılmaz.
- **Nihai aktif 5 türlük katalog (`data/species.csv`, P04-FINAL — 12 Aralık 2026):** Yenilebilir (3): *Agaricus bisporus*, *Pleurotus ostreatus*, *Lentinula edodes*. Zehirli (2): *Agaricus xanthodermus*, *Amanita phalloides*. *Amanita muscaria* (50 tarihsel P03 kaydı; 1 doğrulanmış örnek) ve *Chlorophyllum molybdites* (30 tamamlayıcı P04-R4 kaydı; 1 doğrulanmış örnek) ham dosyaları silinmeden/yeniden etiketlenmeden `historical_inactive` olarak arşivde korunur ve aktif veri seti/fold dosyalarının dışında tutulur. 3+2 kategori dengesizliği çalışma kapsamı sınırlaması olarak belgelenir; değerlendirme sınıf boyutlarını ve macro metrikleri birlikte raporlar.
- **P04-R3 / P04-FINAL onaylı metodoloji:** Birincil marker **tam ITS1–5.8S–ITS2**, pratik hedef tür başına **8–12 doğrulanmış bağımsız biyolojik örnek** (fazla geçerli örnekler yapay denge için atılmaz; eski 15 haplotip/tür engeli emekliye ayrıldı), özdeş ITS paylaşan farklı doğrulanmış örneklerin korunması, birincil **LOSO** (Leave-One-Specimen-Out) ve ikincil **LOHO** (Leave-One-Haplotype-Out) değerlendirmesi. Ayrıntılar Bölüm 18.2'de.
- Aynı bölge: tam ITS1–5.8S–ITS2; ITSx 1.1.3 + GenBank koordinat doğrulaması, yön (reverse complement), uzunluk ve belirsiz baz oranı kontrol edilir. Temiz diziler yalnızca uppercase A/C/G/T karakterlerinden oluşur (`MAX_AMBIGUOUS_BASE_FRACTION = 0.0`). Yapay diziler gerçek veri olarak kullanılmaz.
- Ham dosyalar değişmez. Kaynak, erişim tarihi, accession sürümü, voucher/örnek bilgisi, eleme gerekçesi saklanır. NCBI/UNITE verisinin kullanım ve atıf koşulları kontrol edilir. API e-posta/anahtarları ortam değişkeni ile alınır, repoya yazılmaz.
- **Nihai değerlendirme tasarımı (LOSO + LOHO):** Uygulama, P09 ve P10 için 70 örneklik `data/processed/reference.fasta` + `data/processed/metadata.csv` kullanılır. P13 her sorgu için `loso_folds.csv` (birincil) veya `loho_folds.csv` (ikincil) içindeki `reference_sequence_ids` listesini uygular. Her manifestte 70 uygun fold var. Sabit `validation.fasta` ve `test.fasta` oluşturulmaz.
- **Her değerlendirmede geçerli.** Aynı örneğin tekrar kayıtlarını ve çözülemeyen türler arası etiket çatışmalarını dışarıda tut. Özdeş bir dizi farklı tür etiketleriyle kaydedilmişse kaynak etiketlerini ve inceleme kanıtını sakla.
- Çevrimdışı tekrar üretim için **330 özgün GenBank dosyası** (300 P03 + 30 tamamlayıcı *C. molybdites*), manifestler, arşivlenen 330 kayıtlık ITSx 1.1.3 çıktıları (`results/itsx/p04r4.*`) ve nihai `data/processed/` dosyaları Git ile paylaşılır. Git, manifest SHA-256 kontrolleri için GenBank dosyalarının baytlarını korur. NCBI GenBank dağıtımına kendi kısıtlamasını koymaz. Kaynak ve accession atıfları ile varsa gönderici hakları korunur. [GenBank veri kullanımı](https://www.ncbi.nlm.nih.gov/genbank/about/)

### 3.1 Ortak veri sözleşmesi

`data/processed/metadata.csv` (UTF-8, header zorunlu):

```csv
sequence_id,accession,source,species,category,length_bp,voucher_id,region,source_url,retrieved_at,split
```

- `sequence_id`: proje içinde benzersiz, boşluksuz, örn. `ncbi_KF848691.1`; UNITE için `unite_` öneki. FASTA record.id ile birebir eşleşir.
- `species`: bilimsel iki parçalı ad, örn. `Agaricus bisporus`; `category`: `edible` / `poisonous` (kaynaklı literatür etiketi, tüketim önerisi değildir); `source`: `ncbi` / `unite`.
- `length_bp`: temiz dizinin uzunluğu; `region`: `ITS_full`; `retrieved_at`: ISO tarih; voucher bilinmiyorsa boş bırakılır. `split`: `reference`, `validation`, `test`.
- FASTA başlığı yalnızca `>sequence_id`; dizi uppercase A/C/G/T, boşluk ve gap içermez. Tür etiketi yalnızca metadata'da bulunur.
- `data/raw/manifest.csv`: ham kaynak kayıtları ve ön inceleme alanları (Bölüm 16). `data/processed/qc_log.csv`: sequence_id, status, reason ve gerektiğinde dönüşüm bilgisi. `data/species.csv`: species, category, taxonomy_source_url, category_source_url.
- `reference.fasta` ve `metadata.csv` (11 sütunlu şema, `split="reference"`, `region="ITS_full"`) 70 örnekli aktif kütüphaneyi oluşturur. QB044644.1 hariç tutma kararı `data/reference_exclusions.csv` üzerinden P04 yayın adımında uygulanır.

## 4. Klasör ve dosya yapısı

Tek kök dizin: `mushroom-dna-identification/`. Aşağıdaki yapı hedef mimaridir; P01'de iskelet oluşturulur, sonraki görevler dosyaları doldurur. Gereksiz boş dosya veya sahte çıktı oluşturulmaz. Git'in boş klasör tutmadığı yerlerde `.gitkeep` kullanılabilir.

```text
mushroom-dna-identification/
├── PROJECT_PLAN.md              # Bu belge; ortak sözleşme ve görev listesi
├── README.md                    # Kurulum, komutlar, veri erişimi, kullanım
├── requirements.txt            # Ortak bağımlılıklar
├── .gitignore                   # venv, cache, secret, büyük/geçici çıktılar
├── config.py                    # Kök yollar, skorlar, seed, QC ve eşikler
├── app.py                       # Streamlit giriş noktası
├── data/
│   ├── species.csv              # Tür listesi ve kaynakları
│   ├── raw/
│   │   ├── ncbi/                # Değiştirilmemiş NCBI kayıtları
│   │   ├── unite/               # Değiştirilmemiş UNITE kayıtları/kanıtları
│   │   └── manifest.csv         # Ham kayıt kaynağı ve indirme bilgisi
│   ├── processed/
│   │   ├── metadata.csv         # Temiz dizilerin etiketleri ve split'i
│   │   ├── qc_log.csv           # Eleme ve dönüşüm kayıtları
│   │   ├── reference.fasta      # Tanımlama referansları
│   │   ├── validation.fasta     # Eşik/parametre seçimi
│   │   └── test.fasta           # Nihai değerlendirme
│   └── samples/                 # Demo için testten ayrı seçilmiş örnekler
├── src/
│   ├── models.py                # Paylaşılan dataclass veri tipleri
│   ├── data/
│   │   ├── download_sequences.py # Kaynaklardan veri alma/manifest
│   │   ├── fasta_reader.py       # FASTA ayrıştırma ve format kontrolü
│   │   ├── preprocessing.py      # Kalite kontrolü ve normalizasyon
│   │   └── dataset_split.py      # Sızıntısız, tekrarlanabilir ayrım
│   ├── alignment/
│   │   ├── needleman_wunsch.py   # Global DP ve traceback
│   │   ├── smith_waterman.py     # Local DP ve traceback
│   │   ├── scoring.py            # Ortak alignment ölçüleri
│   │   └── biopython_adapter.py  # Aynı skorlarla referans doğrulaması
│   ├── identification/
│   │   ├── species_identifier.py # Referans karşılaştırma, ranking, ret
│   │   └── blast_adapter.py      # Öneri: makeblastdb ve blastn çağrıları (P14)
│   ├── analysis/
│   │   ├── mafft_adapter.py      # Öneri: MAFFT çağrısı ve MSA okuma (P10)
│   │   ├── similarity_matrix.py  # Pairwise identity matrisi
│   │   ├── genetic_distance.py    # Uzaklık matrisi
│   │   ├── msa_distance.py       # MSA p-uzaklığı ve karşılaştırılan baz sayısı (P10)
│   │   └── phylogenetic_tree.py   # NJ ağacı (P10)
│   ├── evaluation/
│   │   ├── metrics.py            # Sınıflandırma metrikleri
│   │   └── visualization.py      # Confusion matrix ve sonuç grafikleri
│   └── ui/
│       ├── analysis_views.py     # Dataset, matrix, tree, evaluation ekranları
│       └── identification_views.py # Alignment ve identification ekranları
├── scripts/
│   ├── prepare_data.py           # Veri hazırlama komut giriş noktası
│   ├── run_analysis.py           # P09 ikili benzerlik ve uzaklık matrisleri
│   └── run_phylogeny.py          # P10 MAFFT, p-uzaklığı ve ağaçlar
├── experiments/
│   ├── alignment_comparison.py   # NW/SW ve Biopython doğruluk/süre testi
│   ├── identification_benchmark.py # Validation + bağımsız test deneyleri
│   ├── partial_sequence_test.py  # %100/75/50/25 dizi deneyi
│   └── blast_comparison.py       # Öneri: yerel BLAST sonuçları ve ayrı uzak sorgu kaydı
├── tests/
│   ├── test_initialization.py   # P01 ortak temel smoke testleri
│   ├── test_fasta_reader.py
│   ├── test_preprocessing.py
│   ├── test_dataset_split.py
│   ├── test_alignment.py
│   ├── test_identification.py
│   └── test_analysis.py
├── results/
│   ├── tables/                   # CSV metrikler, tahminler, matrisler
│   │   ├── species_feasibility.csv # P02 araştırma sayımları
│   │   ├── inspected_accessions.csv # P02/P02-R incelenen kayıt kanıtları
│   │   └── species_selection_options.csv # P02-R tür ve hedef seçenekleri
│   ├── figures/                  # PNG/SVG grafikler
│   └── trees/                    # Newick ağaçları
└── docs/
    ├── decisions.md              # Ortak kararlar ve değişiklik gerekçesi
    ├── species_research.md       # P02 ve P02-R araştırma/karar kaydı
    ├── report/                   # Teknik rapor
    └── presentation/             # Sunum ve demo akışı
```

Her Python paket klasörüne (src ve alt paketleri, scripts, experiments) `__init__.py` eklenir. Import standardı `from src... import ...`; komutlar kök dizinden çalışır. `Path(__file__)` üzerinden proje kökü bulunur; kişisel mutlak yollar kullanılmaz. `app.py` yalnız UI ve servis çağrısı yapar, algoritma içermez. Tek uygulama, tek veri şeması, tek config kullanılır; paralel `main.py`, farklı `app.py`, ayrı algoritma kopyaları oluşturulmaz.

## 5. Ortak kod sözleşmesi (P01'de birlikte oluşturulur)

Aşağıdaki tip ve imzalar ortak sözleşmedir. P01 raporuna göre beş dataclass `src/models.py` içinde oluşturuldu ve test edildi. Aşağıdaki modül fonksiyonları ise sonraki görevlerde uygulanacak hedef imzalardır. Her modül bu sözleşmeyi kullanır. Mevcut kaynak kod ile planı karşılaştır; uyuşmazlık varsa ekip onayı olmadan değiştirme.

```python
# src/models.py — ortak tipler
@dataclass
class ScoringConfig:
    match: int = 2
    mismatch: int = -1
    gap: int = -2

@dataclass
class AlignmentResult:
    algorithm: str           # "nw" veya "sw"
    score: int
    aligned_query: str
    aligned_reference: str
    query_start: int         # 0-based inclusive
    query_end: int           # 0-based exclusive
    reference_start: int
    reference_end: int
    matches: int
    mismatches: int
    gaps: int                # gap bulunan kolon sayısı
    identity_pct: float      # 0..100
    query_coverage_pct: float
    reference_coverage_pct: float

@dataclass
class ReferenceRecord:
    sequence_id: str
    species: str
    category: str
    sequence: str

@dataclass
class SpeciesMatch:
    species: str
    sequence_id: str
    category: str
    alignment: AlignmentResult
    rank_score: float

@dataclass
class IdentificationResult:
    status: str              # identified / unknown / ambiguous
    predicted_species: str | None
    matches: list[SpeciesMatch]  # tür başına en iyi hit, sıralı
```

```python
# Zeynep (P05, P09, P10)
read_fasta(path: Path) -> dict[str, str]
parse_fasta_text(text: str, *, allow_ambiguous: bool = False, source_name: str = "FASTA input") -> dict[str, str]
read_query_fasta(path: Path, *, allow_ambiguous: bool = False) -> dict[str, str]
normalize_dna_sequence(sequence: str, *, allow_ambiguous: bool = False, label: str = "sequence") -> str
load_reference_metadata(metadata_path: Path = config.PROCESSED_DATA_DIR / "metadata.csv") -> list[dict[str, str]]
load_reference_records(fasta_path: Path = config.PROCESSED_DATA_DIR / "reference.fasta",
                       metadata_path: Path = config.PROCESSED_DATA_DIR / "metadata.csv",
                       species_path: Path = config.DATA_DIR / "species.csv",
                       *, expected_region: str = "ITS_full", expected_split: str = "reference") -> list[ReferenceRecord]
build_similarity_matrix(records: list[ReferenceRecord], scoring: ScoringConfig) -> pd.DataFrame
build_distance_matrix(similarity: pd.DataFrame) -> pd.DataFrame
build_nj_tree(distances: pd.DataFrame) -> Tree

# Duhan (P06, P07, P08, P11, P12)
needleman_wunsch(query: str, reference: str, scoring: ScoringConfig) -> AlignmentResult
smith_waterman(query: str, reference: str, scoring: ScoringConfig) -> AlignmentResult
identify_species(query: str, references: list[ReferenceRecord], algorithm: str,
                 scoring: ScoringConfig, min_identity_pct: float,
                 min_query_coverage_pct: float, min_margin: float) -> IdentificationResult
calculate_metrics(y_true: list[str], y_pred: list[str]) -> dict
```

- Zeynep `src/data/fasta_reader.py` içinde ortak `read_fasta()` ve `load_reference_records()` fonksiyonlarını sağlar (P05 tamamlandı); ayrıca `species.csv`, metadata ve LOSO/LOHO fold sözleşmesini sağlar. Duhan P06–P08, P11, P12 ve P13 modüllerinde bu yükleyiciyi doğrudan kullanır; P06/P07 testleri için küçük sentetik test fixture'ları kullanılabilir.
- Girdi DNA'sı uppercase A/C/G/T, boş değil. NW ve SW doğrusal gap cezası kullanır; başlangıç parametreleri +2/-1/-2. Eşit DP puanında traceback önceliği diagonal > up > left; SW maksimum hücre eşitliğinde ilk row-major hücre. SW sıfır hizalamada boş hizalama, score=0, identity/coverage=0 döndürür. Boş/geçersiz girdi `ValueError` üretir.
- Identity = matches / alignment column count * 100; gap ve mismatch kolonları paydaya dahildir. Coverage = hizalanan sorgu/referans span'ı (end-start) / özgün dizi uzunluğu * 100. Global hizalamada span coverage %100'dür; bu, her bazın eşleştiği anlamına gelmez. NW/SW ham skorları farklı dizi uzunlukları arasında tek başına karşılaştırılmaz.
- Tanımlama: her referansı hizala; `rank_score = identity_pct * query_coverage_pct / 100`. Tür başına en yüksek rank_score'lu kayıt tutulur. Eşitlikte score, sonra sequence_id ile deterministik sıralama; farklı türlerin eşit ya da çok yakın skoru varsa ambiguous. En iyi hit kimlik/coverage eşiğini karşılamıyorsa unknown. İki tür arasındaki rank_score farkı `min_margin` altında/eşitse ambiguous. Eşikler validation setiyle belirlenir, test öncesi dondurulur; hazır evrensel ITS eşiği varsayılmaz. Kısmi diziler ayrı deney olarak değerlendirilir. Bu kural önceden seçilen başlangıç yaklaşımıdır, validation kanıtıyla değiştirilebilir.
- P09 ikili benzerlik ve uzaklık temelini korur. Uzaklık = 1 - global identity_pct / 100. Matris simetrik, köşegen identity 100 / distance 0. P10 için önerilen ana ağaç girdisi, reference dizilerinin MAFFT hizalamasından elde edilen ayrı MSA uzaklık matrisidir. Varsa tür temsilcileri reference setten deterministik seçilir ve aynı MSA uzaklık matrisinden alınır. MSA politikası ve yöntem ayrımı Bölüm 7'de belgelenir.
- Metrics: sınıf bazında ve macro precision/recall/F1, accuracy, confusion matrix, süre; unknown/ambiguous tahminleri bilinen test türlerinde hata olarak sayılır ve ayrı raporlanır. Macro metrikler hedef türler üzerinde hesaplanır. Tüm sonuçlar 0..1, UI yüzdelik gösterim uygulayabilir.
- Sonuç CSV sözleşmesi: `predictions.csv`: sequence_id,true_species,predicted_species,status,algorithm,identity_pct,query_coverage_pct,rank_score,runtime_ms. Unknown/ambiguous için predicted_species alanı ilgili durum etiketi olur. `benchmark_metrics.csv`: algorithm,scenario,n_samples,accuracy,macro_precision,macro_recall,macro_f1,mean_runtime_ms. Farklı deney çıktıları birbirinin üzerine yazılmaz; senaryo/algoritma bilgisi korunur.

## 6. Görev listesi ve kabul kriterleri

Durumlar: `[ ]` başlamadı, `[~]` uygulama/araştırma yapıldı; inceleme veya karar bekliyor, `[x]` ekipçe doğrulanmış ve kapatılmış. Sıradaki görev ayrıca belirtilir. P01 sonrası ekip kendi görevini günceller. Efor tahminleri yalnız iş yükü dengeleme içindir; kesin süre değildir.

| Durum | ID | Sorumlu | Görev / somut teslim | Bağımlılık | Tahmini efor |
|---|---|---|---|---|---|
| [~] | P01 | Ortak | İskelet ve modeller hazır; Zeynep 3/3 test; Duhan kurulumu, sürüm sabitleme ve main entegrasyonu bekliyor | — | 2–3 s/kişi |
| [~] | P02 | Zeynep | Araştırma hazır: 42 kayıt incelendi, 23 ön eleme; CSV takibi ve nihai karar P02-R’de | P01 | 2–3 s |
| [~] | P02-R | Zeynep (karar ortak) | 90 yeni GenBank kaydı incelendi, 24 ön eleme geçişi; *L. edodes* ve koşullu 15/tür (90) önerisi ekip onayında | P02 | 1–2 s (ek araştırma) |
| [~] | P02-R2 | Zeynep (karar ortak) | Beş alternatif, 78 yeni kayıt, 21 ön eleme; önerilen 6 tür, hedef ve yöntem planı ekip incelemesinde | P02-R | Ek araştırma |
| [x] | P03 | Zeynep | Altı onaylı türün her birinde 50 GenBank kaydı, tutarlı manifest ve 15 UNITE bağlantısı doğrulandı | Karşılandı | 4–6 s |
| [x] | P04 | Zeynep | **P04-FINAL tamamlandı:** 5 türlük nihai `reference.fasta`, `metadata.csv`, `loso_folds.csv`, `loho_folds.csv`, `qc_log.csv` (71 doğrulanmış örnek, 32 haplotip, 71/71 LOSO & LOHO, 59/59 test) yayımlandı | Karşılandı | 4–6 s |
| [x] | P04-R3 | Zeynep (ortak onaylı) | Çevrimdışı 300 kayıt denetimi tamamlandı (62 örnek, 31 haplotip). 8–12 örnek hedefi, LOSO/LOHO ve *A. muscaria* değişim kararı ortaklaşa onaylandı | P04-R2 kanıtları | — |
| [x] | P04-R4 | Zeynep | 30 *C. molybdites* kaydı indirildi ve ITSx 1.1.3 (`results/itsx/p04r4.*`) ile denetlendi; yalnızca 1 doğrulanmış örnek (`PZ466444.1`) çıktığı için değişim reddedildi ve 5 türlük P04-FINAL kapsamına geçildi | Tamamlandı | — |
| [x] | P05 | Zeynep | **P05 tamamlandı (Duhan'dan devralındı):** `src/data/fasta_reader.py` (`read_fasta`, `load_reference_records`, kullanıcı sorgu doğrulaması) ve `tests/test_fasta_reader.py` (17 yeni test; toplam 76/76 pytest geçti, 71 `ReferenceRecord` doğrulandı) | Karşılandı | 2–3 s |
| [~] | P06 | Duhan | **Uygulandı, ekip incelemesi bekliyor (15 Aralık).** NW skor matrisi + traceback; elle hesaplanmış örneklerle test | P01 | 4–5 s |
| [~] | P07 | Duhan | **Uygulandı, ekip incelemesi bekliyor (15 Aralık).** SW skor matrisi + traceback; sıfır/kısmi eşleşme testleri | P01 | 4–5 s |
| [~] | P08 | Duhan | **Uygulandı, ekip incelemesi bekliyor (15 Aralık):** Biopython ile 1.122/1.122 skor eşit. scoring.py, Biopython adapter, NW/SW score doğrulama ve süre ölçümü (gerçek P09 entegrasyonu için önkoşul) | P06,P07 | 3–4 s |
| [~] | P09 | Zeynep | **Uygulandı ve doğrulandı (19 Aralık), ekip incelemesi bekliyor.** Global NW benzerliği, uzaklık, tür özeti, ısı haritaları ve QB044644.1 duyarlılık analizi | P04, P05, P06, P08 (karşılandı) | 3–4 s |
| [x] | P10 | Zeynep | **Tamamlandı ve doğrulandı (19 Aralık).** MAFFT v7.526, bağımsız 71/70 örnek hizalamaları, MSA p-uzaklığı, NJ/Newick ve şekiller | P04/P05/P09 ve yerel MAFFT doğrulandı | 4–6 s |
| [~] | P11 | Duhan | **Uygulandı, ekip incelemesi bekliyor (15 Aralık);** uygulama eşikleri ortak karar bekliyor. Reference ranking, top türler, unknown/ambiguous, tanımlama testleri | P05 (hazır), P08; gerçek veri entegrasyonu P04 onaylı veri seti (hazır) | 4–5 s |
| [~] | P12 | Duhan | **Uygulandı, ekip incelemesi bekliyor (15 Aralık).** **Zeynep'ten Duhan'a devredildi:** Accuracy/macro precision/recall/F1 ve confusion matrix; benchmark sonuçlarını doğrula | P04 onaylı veri seti ve değerlendirme tasarımı (hazır), P11 | 3–4 s |
| [~] | P13 | Duhan | **Uygulandı, ekip incelemesi bekliyor (15 Aralık);** sonuçlar ve sınırlılıklar: `docs/integration_guide.md`. Öneri: NW/SW/yerel BLAST+ için ortak benchmark, bağımsız parametre seçimi, tam/kısmi test tahminleri ve süre CSV | P04 onaylı veri seti ve değerlendirme tasarımı (hazır), P11, P12, P14 yerel adaptör | 4–6 s |
| [x] | P14 | Ortak | **P14-FINAL tamamlandı:** 70 örnekli yayın, iki P13 değerlendirme izi, yerel BLAST+ ve uzak NCBI kanıtı doğrulandı. Ekip incelemesine hazır | P04, P05, P11, P13 | 2–3 s/kişi |
| [x] | P15 | Ortak | Tamamlandı. Üç Streamlit sayfası, yerel tanımlama demosu, kayıtlı analiz/benchmark görünümleri ve NW kısmi sorgu denetimi | P09–P14 | 3–4 s/kişi |
| [x] | P16 | Ortak | Temiz ortamda entegrasyon, çevrimdışı yeniden üretim ve üç sayfalı demo doğrulandı. Duhan'ın kendi cihazındaki kontrol bekleniyor. | P14,P15 | 2–3 s/kişi |
| [x] | P17 | Ortak | İngilizce rapor taslağı, bireysel katkı kaydı ve README tamamlandı. Ekip onayı bekleniyor. | P01–P16 | 4–5 s/kişi |
| [ ] | P18 | Ortak | ≥10 dk demo dahil sunum + 5 dk Q&A; teslim paketi kontrolü ve karşılıklı prova | P16,P17 | 2–3 s/kişi |

Bireysel efor tahmini: Zeynep 19–27 saat; Duhan 21–27 saat. Başlangıçta ikisi de 6 bireysel + 6 ortak görev alır. P02-R, Zeynep için ek bir araştırma alt görevidir; nihai kapsam kararı ortaktır. Ek efor yukarıdaki başlangıç tahminine dahil değildir. Veri toplama beklenenden zorlaşırsa Duhan P03/P04'e destek olur; algoritma veya deney gecikirse Zeynep test/benchmark'a destek olur. İki öğrenci de tüm algoritma ve sonuçların temel mantığını öğrenir.

## 7. Deney ve teslim kabul kriterleri

Bu bölüm mevcut sabit bölme tasarımını kayda geçirir. P04-R3 için Bölüm 18'deki LOSO ve LOHO ancak ekip onayından sonra benchmark planına girer. Parametre, eşik ve yöntem ayarları değerlendirme sorgularından bağımsız seçilir.

1. NW/SW: küçük elle hesaplanan örnekler, özdeş dizi, mismatch, gap, farklı uzunluk, SW sıfır, geçersiz girdi ve Biopython optimum skor karşılaştırması. Skorlar aynı scoring parametreleriyle kontrol edilir. Birden fazla optimal hizalama olabileceği açıklanır.
2. **Önerilen sınıflandırma deneyi.** Ekibin Python/NumPy ile yazdığı NW (global) ve SW (local) ile NCBI'nin heuristik `blastn` araması aynı gruplu reference, validation ve test bölümlerini kullanır. `makeblastdb` yerel nükleotit veritabanını yalnız `reference.fasta` üzerinden oluşturur. BLAST adaptörü resmî yürütülebilirleri çağırır; referans kimliği metadata ile eşleşir. NW/SW mevcut rank_score kuralını kullanır. Önerilen BLAST başlangıcı, kimlik ve sorgu kapsama eşiğini geçen tek en iyi HSP'yi referans başına seçmek, tür başına en iyi bit skorunu tutmak ve eşitlikte E-değeri, kapsama ve sequence_id ile kararlı sıralamaktır. HSP kimliği ve sorgu/referans kapsaması ayrı kaydedilir. Eşikler, yakın skor farkı ve arama ayarları validation'da seçilir ve test öncesi dondurulur. Hit bulunmadığında veya eşik altında unknown, yakın tür adaylarında ambiguous raporlanır. Farklı puanlama sistemlerinin ham skorları doğrudan karşılaştırılmaz.
3. **Önerilen tam/kısmi deneyi.** Sabit seed ile her test dizisine %100, %75, %50, %25 senaryoları oluşturulur. Aynı parçalar ve kesim konumları üç yönteme verilir. Validation gerekiyorsa aynı kuralla yalnız validation dizilerinden parçalar oluşturulur. Senaryo bazında kimlik, kapsama, tahmin, süre, Accuracy, precision/recall, Macro F1 ve confusion matrix kaydedilir. Makine, iş parçacığı, araç sürümü, ayarlar ve batch büyüklüğü kaydedilir. Veritabanı hazırlama süresi ayrı raporlanır; sorgu sürelerinde süreç başlatma maliyeti belirtilir. Ortak sonuç CSV sözleşmesi kullanılır. BLAST'a özgü alanlar ayrı deney kanıtı olarak saklanır.
4. **Uzak NCBI BLAST karşılaştırması.** Seçilmiş örneklerde veri tabanı, tarih ve hit'ler ayrı raporlanır. Aynı accession veya aynı örnek uzak veri tabanında bulunabilir. Bu arama yerel üç yöntemli değerlendirme ölçümlerine katılmaz.
5. İsteğe bağlı: referansta olmayan türlerle unknown değerlendirmesi. Eşiklerin gerçek unknown performansını ölçmek için ayrı doğrulama ve test outgroup örnekleri gerekir. Bu yapı yoksa open-set başarısı iddia edilmez.
6. UI: FASTA veya düz DNA girişi, algoritma seçimi, top matches, alignment/identity/coverage, veri görünümü, matrix/tree ve evaluation ekranı. Uygulama gerçek veriyle çevrimdışı demo yapabilmeli. Tür adı önerisi güvenli tüketim kararı değildir uyarısı görünür.
7. Test çıktıları, grafikler ve tablolar yalnız çalıştırılmış gerçek deneylerden üretilir. Başarısızlıklar ve sınırlamalar saklanır; başarı hedefi uydurulmaz. Rapor ve arayüz sayıları aynı CSV çıktılarından alınır.
8. **Önerilen MSA ve ağaç.** MAFFT yalnız reference FASTA üzerinde çoklu hizalama üretir. Korunmuş ve değişken sütunları karşılaştır. Önerilen p-uzaklığı, iki dizide de A/C/G/T olan karşılaştırılabilir sütunlardaki farklı baz oranıdır. Gap ve belirsiz bazlı çift sütunları hesaba katılmaz; politika ve kalite gerekçeleri kaydedilir. Gerekirse kötü hizalanmış sütunlar için tek bir belgelenmiş maske, yalnız referans hizalamasına bakılarak önceden belirlenir. Her çift için karşılaştırılabilir baz sayısı saklanır ve karşılaştırılabilir sütun yoksa uzaklık üretimi durdurulur. Ayrı MSA uzaklık matrisinden Biopython Neighbor Joining (Bio.Phylo) ile Newick ve görsel üretilir. MAFFT bu projede sınıflandırıcı olarak değerlendirilmez. ITS tabanlı ağaç tek marker üzerinden çıkarılan ilişkileri gösterir ve zehirlilik ya da kesin tür filogenisi hakkında hüküm vermez. [MAFFT](https://mafft.ddbj.nig.ac.jp/alignment/software/) · [Biopython Bio.Phylo](https://biopython.org/docs/latest/Tutorial/chapter_phylo.html)

## 8. Çalışma takvimi

| Tarih | Zeynep | Duhan | Ortak kontrol |
|---|---|---|---|
| 10 Aralık (gerçekleşen) | P01 yerel test, P02 araştırma | Doğrulama bilgisi yok | Gün sonu plan güncellemesi |
| 11 Aralık (hedef) | P02-R | P01 doğrulama, sonra P05 | Ortak temel ve veri kapsamı onayı |
| 12–14 Aralık | P02-R gerekirse tamamla, sonra P03 | P05–P07 | Veri uygunluğu ve algoritma smoke test |
| 15–16 Aralık | P04 | P08 | Veri/split ve alignment sözleşmesi entegrasyonu |
| 17–18 Aralık | P09 | P11 | İlk tür tanımlama, matris |
| 19–20 Aralık | P10–P12 | P13 | Validation, parametreleri dondur, test deneyleri |
| 21 Aralık | P15 analysis views | P15 identification views | P14, P15 |
| 22–23 Aralık | P17 rapor bölümleri | P17 rapor bölümleri | P16–P18, iç bitirme |
| 24 Aralık | Son kontrol | Son kontrol | Demo provası, temiz ortam testi |
| 25 Aralık | Teslim | Teslim | Son teslim paketi |

Bu tarihler hedef niteliğindedir, tamamlanma kanıtı değildir. P02-R kararı gecikirse P03 ve P04 buna göre kaydırılır; Duhan algoritma işlerini bağımsız sürdürebilir. Rapor taslağı 12 Aralık'tan itibaren paralel yazılır. Sunum sırası/saati doğrulanınca plan gerektiğinde öne çekilir.

P02-R2 önerisi onaylanırsa P14 yerel adaptörü P13 benchmark'tan önce teslim edilir. Uzak BLAST notu P13'ten sonra hazırlanır. Ek araç işleri P10 (Zeynep, MAFFT), P14 (Duhan, yerel BLAST+) ve mevcut ortak doğrulama görevlerine dağıtılır. Gerekirse takvim ekipçe güncellenir.

## 9. Git ve ajan çalışma kuralları

- `main` yalnız birleşmiş ve çalışan kod içindir. `zeynep` ve `duhan` çalışma dalları; görev dalı gerekiyorsa `zeynep/p03-data-collection` gibi adlandırılır. Ortak P01 önce `main`'e birleşir, sonra iki çalışma dalı aynı commit'ten açılır.
- Her görev öncesinde main'deki güncel plan, modeller, config ve ilgili modüller okunur; son main değişiklikleri çalışma dalına alınır. Kişisel dalda çalışılır. Aynı dosyayı iki kişi eş zamanlı değiştirmez. Ortak dosyaların (models.py, config.py, requirements.txt, app.py, PROJECT_PLAN.md) değişikliği önce koordine edilir.
- Ajan bir görevde yalnız ilgili dosyalara dokunur. Var olan mimariyi değiştirmez, paralel klasör veya alternatif uygulama üretmez, diğer üyenin kodunu izinsiz silmez. Sözleşme yetersizse `docs/decisions.md` için değişiklik önerir, sessizce şema/imza değiştirmez.
- Her görev sonunda: değişen dosyalar, çalışma komutları, test sonuçları, üretilen çıktı, eksikler ve entegrasyon notu kısa biçimde raporlanır. Gerçekten çalıştırılmayan komuta passed denmez. Açıkça TODO olarak bırakılır.
- GitHub Desktop kullanılır; her görev sonunda tek bir İngilizce commit mesajı önerilir (örn. `feat(P06): implement global alignment`). Ajan otomatik commit/push/merge yapmaz. PR başlığı görev ID'sini içerir. Diğer üye değişikliği ve testleri gözden geçirir, ardından main'e merge edilir. `git push --force` kullanılmaz.
- Kaynaklardan alınan kod ve yöntemler referans gösterilir. Gizli anahtar/e-posta kimlik bilgisi, `.venv`, `__pycache__`, yerel IDE/geçici dosyalar commit edilmez. Gerekli küçük veri/sonuç dosyaları paylaşım koşulları uygunsa takip edilir.
- Test komutu (repo kökünden): `python -m pytest -q`. Arayüz: `python -m streamlit run app.py`. P01'de smoke test, sonrasında gerçek modül testleri eklenir.

### Kalıcı mühendislik ve öğrenme kuralları (P01 kararı)

- Üniversite dönem projesi seviyesinde dengeli, okunabilir ve açıklanabilir Python yaz. Aşırı mühendislik veya gereğinden fazla basitleştirme yapma. Gereksiz design pattern, soyut sınıf, kalıtım, DI framework ve katmanlardan kaçın; doğruluk, modülerlik ve test edilebilirliği koru.
- Açık fonksiyonlar, standart dataclass, anlamlı İngilizce adlar, önemli imzalarda type hint, kısa docstring ve gerçekten gerekli yorumlar kullan. Kütüphane kodu ile özgün uygulamayı ayır; dış kaynakları belirt.
- Her görev için öğrenciye ayrıntılı İngilizce ajan promptu hazırlanır. Ajan yalnız verilen görevi gerçekleştirir. Sonuç raporu önemli kodun nasıl ve neden çalıştığını, testleri ve eksikleri açıklamalıdır.
- Her görev sonrasında kod incelemesi yapılır. Sunum öncesi iki öğrenci birlikte dosya dosya kod, algoritma matematiği, bağımlılıklar ve deney yorumlarını çalışır. Yalnız çalışan sonuç yeterli değildir; iki öğrenci kendi katkıları dahil tüm temel sistemi açıklayabilmelidir.
- Belirli bir görevin kapsamı bu plandaki durum tablosu ve gün sonu notlarıyla birlikte okunur. Plan güncellenirken doğrulanmamış iş bitmiş gösterilmez.

### Ajan için başlangıç promptu

Google Antigravity, Zeynep'in sıradaki P04-R3 görevi için Bölüm 18 ve 19'u kullanır. Duhan'ın Bölüm 13'teki devri geçerlidir.

> Önce kökteki PROJECT_PLAN.md dosyasını, docs/decisions.md ve ilgili mevcut kodu oku. Ben [Zeynep/Duhan], görevim [PXX]. Sadece bu görevin kapsamındaki dosyalarda çalış. Ortak veri şemasına, fonksiyon imzalarına, paket yapısına, config'e ve Git kurallarına uy. Başka görevleri kendiliğinden başlatma veya alternatif mimari kurma. Testleri çalıştır; değişiklikleri, gerçek çıktıları ve eksikleri bildir. Ortak sözleşmeyi değiştirmek gerekirse gerekçeli öneri sun; onay olmadan değiştirme.

## 10. İlk kurulum ve hedef komutlar

PowerShell, repo kökünden:

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
python -m pytest -q
```

P01’de `python -m streamlit run app.py` başlangıç ekranı ve `python -m pytest -q` smoke testleri çalışmıştır (ajan raporu ve Zeynep test çıktısı). P03 komutu `python -m scripts.prepare_data --pilot` gerçek `NCBI_EMAIL` gerektirir. Aynı seçeneklerle `--resume` kayıtlı accession seçimini kullanır. Sonraki görevlerde aşağıdaki diğer giriş noktaları oluşturulacaktır:

```powershell
python -m scripts.run_analysis
python -m experiments.alignment_comparison
python -m experiments.identification_benchmark
python -m experiments.partial_sequence_test
python -m streamlit run app.py
```

## 11. Kaynak başlangıç listesi

- NCBI GenBank: https://www.ncbi.nlm.nih.gov/nuccore/
- UNITE: https://unite.ut.ee/
- Schoch et al. (2012), ITS fungal DNA barcode: https://doi.org/10.1073/pnas.1117018109
- Needleman & Wunsch (1970): https://doi.org/10.1016/0022-2836(70)90057-4
- Smith & Waterman (1981): https://doi.org/10.1016/0022-2836(81)90087-5
- Biopython: https://biopython.org/docs/latest/Tutorial/
- NCBI BLAST: https://blast.ncbi.nlm.nih.gov/Blast.cgi
- Streamlit: https://docs.streamlit.io/

Veri/algoritma/araç kullanımı sırasında ek kaynaklar `docs/decisions.md` veya rapor kaynakça taslağına eklenir. Bu liste başlangıç kaynaklarıdır; gerçek deney verisi veya erişim doğrulaması değildir.


## 12. Gün sonu çalışma kaydı — 10 Aralık 2026

Bu bölüm Zeynep'in paylaştığı P01/P02 ajan raporları ve kendi terminal çıktısı esas alınarak güncellendi. Yerel GitHub reposunun dosyaları veya Git geçmişi bu belge güncellemesinde bağımsız olarak incelenmedi. Dosya listeleri ve biyolojik araştırma sayıları ajan raporundan aktarılmıştır; Duhan ve ekip incelemesi sırasında doğrulanmalıdır.

### 12.1 P01 — Project Initialization & Shared Architecture

**Durum:** geliştirme hazır, Zeynep yerel testi başarılı; ekip onayı ve entegrasyon açık.

| Dosya / işlem | Bildirilen sonuç |
|---|---|
| `config.py` | `Path(__file__)` ile ortak kök/dizin yolları, seed=42, `DEFAULT_SCORING` +2/-1/-2; QC ve identification eşikleri henüz belirlenmedi |
| `src/models.py` | Bölüm 5'teki beş dataclass, ortak tip ve alan sözleşmeleri |
| `app.py` | Veri seti olmadan açılan Streamlit başlangıç ekranı ve tüketim güvenliği uyarısı |
| `requirements.txt` | Sekiz onaylı bağımlılık; sürümler henüz sabit değil |
| `tests/test_initialization.py` | Üç smoke test: config/dizinler, ortak modeller ve varsayılanlar |
| `README.md`, `docs/decisions.md`, `.gitignore`, `PROJECT_PLAN.md` | Kurulum, kararlar, Git hariç tutmaları, kalıcı okunabilirlik kuralları |
| Paket ve klasör iskeleti | 9 paket initializer, 9 `.gitkeep` bildirildi; gelecekteki algoritmalar henüz yok |

**Ajanın Windows x64, Python 3.12.10 ortamında bildirdiği sürümler** (kurulum önerisi/pin değildir):

| Paket | Bildirilen sürüm |
|---|---|
| biopython | 1.88 |
| numpy | 2.5.5 |
| pandas | 3.1.2 |
| matplotlib | 3.11.2 |
| seaborn | 0.13.2 |
| scikit-learn | 1.10.0 |
| streamlit | 1.68.0 |
| pytest | 9.2.0 |

Ajan geçici Python 3.12.10 runtime kullanmıştır (Windows launcher kayıtlı interpreter bulamamış). Duhan normal yerel Python 3.12 kurulumunu tercih etmeli; Zeynep de kullandığı interpreter'ı teyit edebilir. Sürümler `python -m pip list` ile yeniden karşılaştırılır, ortak çalışan sürümler onaydan sonra sabitlenir.

- Ajan P01: 3 passed in 0.07s; `pip check` başarılı, Streamlit HTTP 200 ve app test başarılı, `git diff --check` başarılı bildirdi.
- **Zeynep'in kendi terminal çıktısı:** `python -m pytest -q` → **3 passed, 1 warning in 0.04s**. Uyarı `.pytest_cache` klasöründe Windows WinError 5 erişim izni; test başarısızlığı değil. Gerekirse `python -m pytest -q -p no:cacheprovider` ile cache devre dışı bırakılabilir. Bu ikinci komutun sonucu henüz paylaşılmadı.
- Duhan testi, ortak dependency pinleri, P01 commit/push/main merge ve branch senkronizasyonu teyit edilmedi. GitHub Desktop'ta gerçek durumu kontrol et.

### 12.2 P02 — Species Research & Dataset Feasibility

**Durum:** araştırma hazır, nihai tür/sayı kararı açık. P02-R gerekli.

Ajanın bildirdiği NCBI sonuçları:

| Tür | Akademik kategori | ITS başlık araması | İncelenen | Ön elemeyi geçen | Yaklaşık 30 kayıt hedefi |
|---|---|---:|---:|---:|---|
| Agaricus bisporus | edible | 342 | 7 | 5 | feasible |
| Pleurotus ostreatus | edible | 845 | 7 | 5 | feasible |
| Amanita caesarea | edible | 17 | 7 | 2 | insufficient_data |
| Amanita phalloides | poisonous | 122 | 7 | 6 | conditionally_feasible |
| Agaricus xanthodermus | poisonous | 126 | 7 | 1 | conditionally_feasible |
| Omphalotus olearius | poisonous | 34 | 7 | 4 | conditionally_feasible |
| Toplam | 3+3 aday tür | — | 42 | 23 | Nihai uygunluk bilinmiyor |

10 açıkça kısmi kayıt, 8 ileri inceleme gerektiren kayıt, 1 özdeş tekrar ve 23 ön eleme geçişi bildirildi. Örnekler olası ITS bütünlüğüne göre kısmen seçildiğinden bu geçiş oranları tüm arama sonuçlarına genellenemez. ITS başlık araması sayısı tam ITS, kaliteli ve bağımsız biyolojik örnek sayısı değildir.

UNITE araştırması: altı aday için adlandırılmış Species Hypotheses bulunduğu; `MH857427` accession kaydının hem NCBI hem UNITE'ta bulunduğu; *A. caesarea* exact-name aramasında 27 INSD satırı ve UNITE'ın kendi sequence listing'inde 0 satır bulunduğu bildirildi. Bu satır sayıları bağımsız kayıt sayısı olarak yorumlanmaz. Ana kaynak NCBI, destekleyici kaynak UNITE olmaya devam eder. İlgili bağlantılar: https://unite.ut.ee/search.php ve https://unite.ut.ee/bl_forw.php?id=2573680.

**P02 çıktıları (ajanın oluşturduğunu bildirdiği):**

- `data/species.csv` — mevcut altı aday ve kaynaklar; **provisional**, henüz onaylı nihai tür listesi değil.
- `docs/species_research.md` — bilimsel araştırma ve referanslar.
- `results/tables/species_feasibility.csv` — sorgu ve uygunluk sonuçları.
- `results/tables/inspected_accessions.csv` — 42 incelenen accession için kanıt.

Ajanın raporuna göre `README.md`, `PROJECT_PLAN.md`, `app.py`, `config.py`, `src/__init__.py`, `src/models.py` ve `tests/test_initialization.py` içindeki onaysız proje adı, açıklayıcı “Mushroom DNA Identification” başlığıyla değiştirildi. P02 sonrası 3 passed in 0.04s ve Streamlit başlık/uyarı testi başarılı bildirildi. Ortak şema/model mantığı değiştirilmediği bildirildi.

**11 Aralık doğrulaması:** Üç P02 CSV'si çalışma dalında Git tarafından izleniyor ve ignore edilmiyor. Şemalar, 42 accession, 23 ön eleme ve tür bazında sayımlar yeniden doğrulandı. 10 Aralık kayıtları korunarak 11 Aralık bulguları eklendi (Bölüm 14).

### 12.3 Açık işler ve gün sonu devri

| İş | Sorumlu | Durum |
|---|---|---|
| P01 ortak temel doğrulama, sürümler ve main entegrasyonu | İkisi | Bekliyor / teyit gerekli |
| P02 araştırma dosyaları ve Git takibi | Zeynep | 11 Aralık'ta yerel repoda doğrulandı |
| P02-R tür seçimi | Zeynep; karar ortak | Araştırma ve öneri hazır, ekip kararı bekliyor |
| P05 FASTA Reader | Duhan | P01 ortak temel onayı sonrası başlayabilir |
| P03 Data Collection | Zeynep | P02-R kapsam onayı bekliyor |
| P04 QC ve split | Zeynep | P03 ve P05 bekliyor |

Daha önce önerilen görev commit mesajları: P01 `feat(P01): initialize project foundation` (onaysız proje adı çıkarılmış öneri); P02 `docs(P02): document mushroom species and ITS dataset feasibility`. Bunlar öneridir, yapılmış commit kanıtı değildir.

## 13. Duhan için başlangıç rehberi ve ajan devri

### 13.1 İlk olarak GitHub Desktop

1. Repository erişimini kabul et; `mushroom-dna-identification` reposunu GitHub Desktop üzerinden clone et (veya mevcut clone'u aç). VS Code'da repo kökünü aç.
2. GitHub Desktop'ta **Fetch origin** / gerekiyorsa **Pull origin** ile güncelle. `main` dalını açıp P01 ortak temelinin mevcut olup olmadığını kontrol et. P01 henüz `main`'de değilse Zeynep ile review/entegrasyonu koordine et; başka bir iskelet kurma.
3. P02 araştırması Zeynep dalında kalmışsa aynı güncel `PROJECT_PLAN.md` dosyasını ve gerekli araştırma commit'lerini ekipçe paylaş. P01 temeli ile güncel planın hangi commit/dalda olduğu doğrulanmalıdır. Başkasının uncommitted değişikliklerini ezme.
4. Kendi `duhan` dalını ortak, onaylanmış `main` tabanından aç veya mevcut dalı güncelle. Merge/PR işlemlerini ekip onayıyla yap. Zeynep'in kişisel dalında kendi kodlarını geliştirme.
5. `README.md`, `PROJECT_PLAN.md` (özellikle 0, 3, 5, 6, 9, 12–14), `docs/decisions.md`, `config.py`, `src/models.py`, `tests/test_initialization.py` dosyalarını oku. Ortak sözleşmelerin aynılığını doğrula.
6. Ortak P03 veri sürümü paylaşıldığında GitHub Desktop'ta ekibin belirlediği dalı güncelle. README'deki PowerShell kontrolüyle 300 GenBank dosyasının manifest SHA-256 değerlerini doğrula. Bu arşiv çevrimdışı kullanılır. Otomatik indirici eksik dosyaları kayıtlı accession sürümleriyle yeniden almak için korunur.

### 13.2 Yerel kurulum (Windows + VS Code)

GitHub Desktop ve VS Code'un kurulu olması gerekir. Python 3.12 (Windows x64) kur; `py -3.12 --version` ile doğrula. Komut bulunmazsa önce Python kurulumunu/launcher veya PATH'i düzelt; başka Python sürümüne sessizce geçme. VS Code Python extension'ı kullanılabilir. Zeynep'in `.venv` klasörünü kopyalama.

Repo kökünde PowerShell:

```powershell
py -3.12 --version
py -3.12 -m venv .venv
.\.venv\Scripts\Activate.ps1
python --version
python -m pip install -r requirements.txt
python -m pip check
python -m pip list
python -m pytest -q
python -m streamlit run app.py
```

VS Code'da `Python: Select Interpreter` üzerinden repo içindeki `.venv/Scripts/python.exe` seç. Streamlit açıldıktan sonra tarayıcıda başlangıç ekranı ve tüketim güvenliği uyarısını kontrol et; terminalde Ctrl+C ile durdur. PowerShell aktivasyonu engellenirse repo kökünden doğrudan `.\.venv\Scripts\python.exe -m pip install -r requirements.txt` gibi komutlar çalıştırılabilir; sistem güvenlik ayarlarını gereksiz değiştirme. Cache izni uyarısı oluşursa Bölüm 12.1'deki cache'siz test komutu kullanılabilir.

**Beklenen doğrulama:** Python 3.12, 8 doğrudan bağımlılık kurulu, `pip check` başarılı, mevcut üç smoke test başarılı, uygulama gerçek DNA olmadan açılıyor, ortak modeller ve parametreler planla uyumlu. Gerçek sonuçları Zeynep'e ilet. Sürümler ortaklaşa kararlaştırılıp `requirements.txt` güncellenir; bu ortak dosyayı tek taraflı değiştirme.

### 13.3 Duhan'ın ilk geliştirme görevi — P05 FASTA Reader

P01 ortak temelini doğruladıktan sonra P05 için ayrı İngilizce detaylı görev promptu kullan. P02-R/P03'ü beklemesine gerek yoktur. Bu bölüm yalnız başlangıç bağlamıdır, P05 uygulamasının tamamlandığı anlamına gelmez.

- Hedef dosya: `src/data/fasta_reader.py`; test: `tests/test_fasta_reader.py`.
- Ortak imza (Bölüm 5): `read_fasta(path: Path) -> dict[str, str]`. FASTA record.id, `sequence_id` ile eşleşir. Gerçek veri sözleşmesi Bölüm 3.1'de tanımlıdır.
- Biopython FASTA okuma özelliklerinden yararlan; boş/bozuk dosya, geçersiz karakterler ve tekrar eden ID'ler için açık davranış belirle ve test et. Hedef temiz FASTA uppercase A/C/G/T; ham veri ayrıştırma/QC görevleriyle karışmaması için Zeynep ile hatalı kayıt davranışını koordine et. Şema veya imza değişikliği gerekiyorsa önce onay al.
- Küçük, açıkça test amaçlı fixture'lar kullanılabilir. Gerçek veri veya accession uydurma; P03/P04 işini tekrar yapma.
- P05 sonrası sırasıyla P06 NW, P07 SW, P08 scoring/Biopython doğrulaması; bu görevler ayrıca prompt ve review ile başlatılır. P11'in gerçek veri entegrasyonu için P04, deneyler için görev tablosundaki diğer bağımlılıklar gerekir.
- Öğrenci, FASTA formatını, dictionary dönüşünü, hata kontrollerini ve test örneklerini açıklayabilmelidir. Her görevden sonra gerçek test sonuçları, değişen dosyalar, kararlar, eksikler ve tek GitHub Desktop commit mesajı raporlanır.

### 13.4 Duhan'ın ajanına ilk başlangıç mesajı (English)

```text
You are working with Duhan on the CENG461 repository mushroom-dna-identification.
Read PROJECT_PLAN.md in full, especially sections 0, 3, 5, 6, 9, 12, 13 and 14.
Also read README.md, docs/decisions.md, config.py, src/models.py and the existing smoke tests.
The current task is to verify the shared P01 foundation on Duhan's Windows/Python 3.12 setup,
not to create a new architecture. Check the actual branch, files, dependencies, tests and
Streamlit welcome page. Report actual commands, versions, results and blockers.
Do not change shared contracts, pin dependencies without team approval, implement another
student's tasks, commit, push or merge automatically. Once P01 is verified and the team has
approved the shared main baseline, wait for the separate detailed P05 FASTA Reader prompt.
Zeynep will continue P02-R; do not start her dataset research or collection tasks.
Use readable, moderately engineered undergraduate-level Python. Both students must be able
to explain every major implementation decision and algorithm at the presentation.
```

## 14. P02-R — Species Selection Refinement

**11 Aralık 2026:** Araştırma ekip incelemesine hazır. Kapsam kararı açık ve P03 bu karara bağlıdır. 90 yeni GenBank kaydının 24'ü ön elemeyi geçti. *A. caesarea* için 22 yeni kayıtta iki geçiş bulundu, iki tarih toplamında dört ön eleme geçişi var. *L. edodes* için 16 kayıtta yedi geçiş bulundu. *A. xanthodermus*, *O. olearius* ve *A. phalloides* için yeni geçiş sayıları sırasıyla 9/15, 2/22 ve 4/15. Dört ayrı *O. olearius* UNITE voucher kaydı da kaynak ve takson denetimi için aday olarak kaydedildi. *A. phalloides* incelemesinde 15 farklı accession aynı sınırlandırılmış ITS aralığını taşıyordu. [Araştırma ve kayıt kanıtları](docs/species_research.md)

**Öneri:** B seçeneği ile *A. caesarea* yerine *L. edodes* düşünülmeli. Altı tür, 3/3 kategori dengesi ve *Agaricus* cins içi karşılaştırması korunur. 15/tür ve toplam 90 koşullu toplama hedefidir. *Omphalotus* kayıtlarının takson ve kapsam uyumu ile *A. phalloides* bağımsız ITS grup sayısı henüz yeterli düzeyde doğrulanmadı. [Seçenek tablosu](results/tables/species_selection_options.csv)

**P03 önkoşulu:** İki ekip üyesi tür listesini ve hedefi onaylar, ardından `data/species.csv` ortak şemaya uyarak güncellenir. P03, mevcut accession'ları ve voucher/kültür bağlantılarını eşleştirerek başlar. Sınırlayıcı türler üç split için yeterli bağımsız grup sağlayamazsa hedef ekipçe yeniden değerlendirilir. Temiz dizi ve split sayıları P04'te belirlenir.

**Amaç:** P02 kanıtlarını kullanarak 6 tür ve yaklaşık 180 dizi hedefinin bilimsel/teknik olarak uygulanabilir olup olmadığına karar vermek. 30/tür zorunlu değildir; güvenilir ve bağımsız örnekler önceliklidir.

1. P02 dosyalarını oku; 42 accession kaydını ve CSV'leri kontrol et. Tür bazında toplam hit, incelenen ve uygun kayıt ayrımını koru.
2. *Amanita caesarea* için alternatif sorgular, uygun sinonimler, tam ITS anotasyonu ve UNITE kayıtları üzerinden ek kanıt ara. Yeterli bağımsız örnek olmadığı durumda bunu açıkça kaydet.
3. Mevcut 6 türü daha düşük ve dengeli kayıt sayısıyla koruma seçeneğini araştır. Aynı cins *Amanita* ve *Agaricus* karşılaştırmalarının değerini, gruplu %60/%20/%20 ayrımı ve test örnek sayısı üzerindeki etkisini değerlendir.
4. Önerilen *Lentinula edodes* alternatifini (gerekirse başka gerekçeli edible adaylarını) taksonomi, literatür kategorisi ve gerçek GenBank ITS örnekleriyle tara; sadece title hit sayısına dayanma. Mevcut *Amanita* cins içi karşılaştırmasının kaybedilmesi gibi ödünleşmeleri belirt.
5. Diğer koşullu türlerde de uygun tam ITS ve bağımsız örnek bulma ihtimalini araştır: özellikle *A. xanthodermus* ve *O. olearius*; *A. phalloides* için de kalite ve bağımsızlık belirsizliğini koru. Gerekirse güvenilir alternatifler öner; izinsiz değiştirme.
6. Seçenekleri tek tabloda karşılaştır: önerilen 6 tür, hedef/tahmini uygulanabilir kayıt sayısı, kategori dengesi, aynı cins karşılaştırmaları, veri kalitesi, split fizibilitesi, eksik kanıtlar. Tahmini sayıları nihai veri sayısı gibi gösterme.
7. Gerekçeli tür listesi ve veri sayısı hedefi öner; **iki ekip üyesinin onayı** sonrası `data/species.csv` güncellenir. `docs/species_research.md`, `results/tables/species_feasibility.csv`, `results/tables/inspected_accessions.csv` ve bu planın ilgili bölümlerinde karar/kanıtlar tutarlı tutulur. Tarih ve sorguları kaydet, önceki kanıtları silme; yeni araştırma ile ayırt edilebilir kıl.
8. Sadece sınırlı ön araştırma/örnek kayıt incelemesi yapılır. P03 toplu indirme pipeline'ı, P04 nihai QC/split, model/algoritma, yeni paket ve arayüz bu görevin dışındadır. Testleri çalıştır, gerçek sonucu ve tek commit önerisini raporla.

**Kabul kriteri:** altı türün (veya ortak onaylı revize kapsamın) kaynaklı listesi, gerçek kayıt örnekleri, dengeli veri hedefi, bağımsız örnek/split riskleri ve P03 için uygulanabilir seçim kriterleri belgelenmiş olmalı; ekip kararını onaylamadan P03 başlamaz. Nihai uygun kayıt sayısı ancak P03/P04 sonrası bilinir.

**Devam sırası:** Zeynep P02-R → kapsam onayı → P03 → P04 (P05 bağımlılığı); Duhan P01 doğrulama → P05 → P06 → P07 → P08. Sonraki görevler Bölüm 6'daki bağımlılıklarla yürütülür.

## 15. P02-R2 — Son tür seçimi ve yöntem önerisi

**12 Aralık 2026. Ekip incelemesinde.** Beş alternatif için NCBI ve UNITE sorgulandı. 77 aday kaydı ile bir takson çapraz kontrolü incelendi ve 21 kayıt ön elemeyi geçti. Sorgu adetleri ve ön geçişler bağımsız örnek olarak sayılmaz. [Araştırma ve kanıtlar](docs/species_research.md)

**Önerilen altılı (C).** Akademik edible etiketi *Agaricus bisporus*, *Pleurotus ostreatus*, *Lentinula edodes*. Akademik poisonous etiketi *Agaricus xanthodermus*, *Amanita phalloides*, *Amanita muscaria*. *Agaricus* cins içi farklı kategori karşılaştırması korunur. *Amanita* çifti aynı kategori içinde yorumlanır. *A. muscaria* için dar tür kapsamı ve kaynak voucher teyidi, *A. phalloides* için birbirinden ayrılabilir ITS grupları önceliklidir.

**Onay ve devir.** Zeynep ve Duhan C seçeneğindeki altı türü onayladı. `data/species.csv` mevcut şemayla güncellendi. P03 önce sınırlayıcı türlerde voucher, izolat ve accession ilişkilerini denetler. P04 aynı örnek ve özdeş ITS gruplarını ayırmadan split yapar. Araç ve görev kapsamı ortak onaya tabidir. P02-R kayıtları geçmiş araştırma kanıtı olarak tutulur. [Tür seçenekleri](results/tables/species_selection_options.csv) · [Karar günlüğü](docs/decisions.md)

## 16. P03 — Automated Data Collection

**12 Aralık 2026 çalışma kaydı.** Her iki öğrenci altı türü onayladı. Pilot ve genişletme için tek katalog `data/species.csv`. Geçici pilot kataloğu emekliye ayrıldı. Önceki araştırma tabloları ve pilotun kaydedilmiş sorgu ve accession listesi korunuyor.

`src/data/download_sequences.py` ve `scripts/prepare_data.py` Entrez araması, sürümlü GenBank indirme, kaldığı yerden devam etme ve ön eleme sağlar. Zeynep'in kaydettiği 36 canlı pilot kaydı ve manifesti doğrulandı. Altı türün her birinde altı dosya ve sıfır pilot indirme hatası var. 33 kayıt muhtemelen tam ITS, üçü kısmi ve 23 kayıtta manuel inceleme bayrağı bulunmuyor. Çevrimdışı tekrar 36 dosyanın tamamını yeniden kullandı. 15 UNITE INSD bağlantısı var, ek UNITE dizisi yok. Öncelikler *A. muscaria* dar tür ataması, *A. phalloides* özdeş ITS grupları ve *A. xanthodermus* UNITE SH etiketi uyuşmazlığıdır. [Toplama sonuçları](docs/data_collection.md) · [UNITE kanıtı](data/raw/unite/verification.csv)

Ham manifest `sequence_id,accession,source,requested_species,reported_species,category,length_bp,voucher_id,isolate_id,strain_id,region,source_url,retrieved_at,raw_file,preliminary_status,notes` alanlarıyla başlar. İlaveler kayıt açıklaması, özellikler, kültür ve koleksiyon bilgisi, yayın, accession alias'ları, bütünlük ve dizi hash'leri ile ITS aralığı/grup dayanağını kaydeder. Bölüm 3.1'deki işlenmiş metadata sözleşmesi geçerlidir.

Genişletilmiş çalışmada 253 yeni indirme ve 36 pilot dosyası olmak üzere 289 GenBank dosyası alındı. Telafi çalışması sekiz *A. muscaria* erişimini ve üç TLS proje ana kaydının yerine seçilen adayları indirdi. Son seçimde altı türün her birinde 50, toplam 300 kayıt doğrulandı. *L. edodes* adımındaki `WinError 5` sonrasında ham dosyalar ve manifest tutarlı bulundu. Eski hata durumundaki özet satırı çevrimdışı doğrulamayla düzeltildi. [İlk hata kaydı](data/raw/ncbi/initial_expanded_failures.csv) · [Toplama özeti](results/tables/data_collection_summary.csv)

116 kayıt muhtemelen tam ITS ve bunların 84'ünde manuel inceleme bayrağı yok. P04'te *A. muscaria* dar tür atamaları, *A. phalloides* özdeş ITS grupları ve *A. xanthodermus* SH uyuşmazlıkları incelenir. ITS sınırları, yön, belirsiz bazlar ve tekrar eden örnekler kontrol edildikten sonra 90/120/180 bağımsız dizi hedefleri ve bölme uygunluğu değerlendirilir. [Tür bazında sonuçlar](docs/data_collection.md)

## 17. P04 — ITS ön işleme ve veri uygunluğu

Bu bölüm P04, P04-R ve P04-R2'nin tarihsel sonuçlarını ve o tarihteki önerileri saklar. Sıradaki çalışma Bölüm 18'deki çevrimdışı P04-R3 incelemesidir.

300 ham kayıt yerelde doğrulandı. 24 kayıtta ITS1–5.8S–ITS2 sınırları desteklendi. 19 kayıt kabul edildi, 171 kısmi kayıt reddedildi ve 110 kayıt incelemeye alındı. Kabul edilen *A. phalloides* kayıtları bir 594 bp ITS dizisini paylaşıyor ve tek bağımsız analiz grubu oluşturuyor. Diğer beş türde kabul edilmiş bağımsız grup bulunmuyor. Üç türün arşivinde tam bölgeyi tek bir özellik olarak bildiren kayıtlar için ayrı sınır kanıtı gerekli. *A. muscaria* OR058506.1 etiketi voucher ve çok lokuslu çalışmayla destekleniyor, ITS sınır incelemesi sürüyor. İki *A. xanthodermus* SH uyuşmazlığı korunuyor. [P04 raporu](docs/data_preprocessing.md) · [Tür sayımları](results/tables/preprocessing_summary.csv)

`python -m scripts.prepare_data --preprocess` QC tablolarını çevrimdışı üretir. `--split` seçeneği seed=42 ve %60/%20/%20 kuralını uygular ve her türde 15 bağımsız grup olmadan FASTA veya metadata yazmaz. Şimdiki arşivde *A. phalloides* için en az 14, öteki türlerin her biri için 15 ek doğrulanmış grup gerekli. 90/120/180 hedefleri değişmedi. P05 ve sentetik fixture'larla algoritma çalışmaları devam edebilir. Gerçek referans tabanlı P09–P14 deneyleri onaylı veri setini bekler. [QC günlüğü](data/processed/qc_log.csv)

### P04-R — ITSx ile çıkarım ve uygunluk değerlendirmesi

Yukarıdaki sayılar P04'ün GenBank anotasyonu tabanlı ilk çalışmasına aittir. ITSx 1.1.3 aynı 300 kayıtta 108 doğrulanmış tam profil çağrısı üretti. GenBank ile 20 sınır uyuşmazlığı incelemede tutuldu. Birleştirilmiş QC 92 tam aralık, 46 kabul, 186 ret ve 68 inceleme verdi. İlk QC tabloları `results/tables/p04_baseline/` altında saklandı. [Yöntem karşılaştırması](results/tables/its_extraction_comparison.csv)

Bağımsız gruplar *A. bisporus* 6, *P. ostreatus* 10, *L. edodes* 6, *A. xanthodermus* 4, *A. phalloides* 3 ve *A. muscaria* 1. Öncelik tam ITS ve doğrulanmış voucher ile bu türlerin açıklarını hedeflemek. ITS2 ayrı bir değerlendirme seçeneği olarak incelenebilir. Ekip onayı olmadan tür listesi, tam ITS tanımı, 15 grup sınırı veya değerlendirme yöntemi değiştirilmez. Nihai split üretilmedi. [P04-R kanıt ve kurulum](docs/data_preprocessing.md#p04-r-results)

### P04-R2 — Hedefli veri kurtarma ve ITS2 karşılaştırması

P04-R'deki 68 inceleme kaydı yeniden değerlendirildi. WDG4 örnek kimliği yayınla doğrulandı ve *A. phalloides* tam ITS grubuna bir bağımsız birim eklendi. GenBank ve ITSx arasındaki 20 sınır uyuşmazlığı incelemede kaldı. Tam ITS'te 92 aralık, 47 kabul ve 31 bağımsız grup var. ITS2'de 173 aralık, 86 kabul ve 27 grup var. *A. muscaria* ITS2 grubunun QC referansıyla örtüşmesi nedeniyle ITS2 bu tür için uygun grup sağlamadı. [Marker karşılaştırması](results/tables/marker_feasibility_comparison.csv)

Tam ITS ve onaylı altı tür korunarak ilk tamamlayıcı taramada tür başına en fazla 20 aday önerilir. Öncelik *A. muscaria*, *A. phalloides* ve *A. xanthodermus*. Canlı komut `NCBI_EMAIL` eksikliği nedeniyle başlamadı ve ek kayıt indirilmedi. Tam ITS için 90 hedefinde 59 bağımsız grup eksik. 10 grup/tür seçeneği de mevcut altı türle uygulanamıyor. Marker, tür kapsamı, veri boyutu ve değerlendirme tasarımı ekipçe onaylanana kadar nihai FASTA ve metadata üretilmez. [Tür bazında eksikler](results/tables/dataset_recovery_summary.csv) · [Yerel komutlar](docs/data_preprocessing.md#bounded-supplementary-run)

## 18. P04-R3 — Biyolojik örnek ve haplotip temelli fizibilite incelemesi ve sonuçları

**Onay durumu.** Zeynep P04-R3 çevrimdışı incelemesini onayladı ve 300 kaydın tamamı yeniden değerlendirildi. Ortak veri sözleşmesi (`metadata.csv`, `reference.fasta`, `validation.fasta`, `test.fasta`), geçici 8–12 örnek hedefi, hedefli ek veri toplama ve LOSO/LOHO değerlendirme protokolü için **Duhan'ın ortak onayı** beklenmektedir. Onaylı altı tür, tam ITS1–5.8S–ITS2, dar *Amanita muscaria* tür kapsamı, mevcut 15 grup yayın engeli ve 300 özgün GenBank dosyasının SHA-256 bütünlüğü korunmuştur. P04-R2 temeli `results/tables/p04r2_baseline/` altında saklandı.

**Uygulanan yöntem değişiklikleri (çevrimdışı ön işleme).**
- **Örnek ve haplotip ayrımı:** `src/data/preprocessing.py` içinde doğrulanmış biyolojik örnek grupları (`specimen_group`), haplotip grupları (`haplotype_group`) ve geçmiş P04-R2 karşılaştırması için eski sızıntı grupları (`leakage_group`) ayrı hesaplanır. Aynı örneğe ait tekrarlar tek örnek sayılır (*L. edodes* `MP15`'in 4 kaydı → 1 örnek); özdeş ITS paylaşan farklı doğrulanmış örnekler ayrı örnek olarak korunur; örnek bağımsızlığı belirsiz kayıtlar `uncertain` olarak ayrı raporlanır; türler arası etiket çatışmaları incelemede tutulur. Ek eşlemeler ortak `metadata.csv` şemasını değiştirmeden `results/tables/p04r3_specimen_haplotype_map.csv` dosyasında saklanır.
- **ITS sınır standardizasyonu:** `src/data/itsx.py` ve `src/data/preprocessing.py` içinde tüm bileşenleri (SSU–ITS1–5.8S–ITS2–LSU) ham dizi üzerinde doğrulanan ITSx koordinatları, GenBank anotasyonu ile farkın yalnızca aynı zincirde ve doğrulanmış flanking rRNA bölgesi içinde kalan yerel bir birleşim kayması (≤10 bp ve flank uzunluğunun yarısından küçük) olduğu durumlarda standart seçilir. 20 P04-R2 uyuşmazlığının tamamı (19 *A. phalloides* 2 bp 3' LSU kayması + 1 *A. xanthodermus* `OM859367.1` 4 bp 3' LSU kayması) ITSx koordinatlarına standardize edildi (`results/tables/p04r3_boundary_decisions.csv`). Orijinal GenBank koordinatları ve alternatif hash'ler korunur; böylece `KT003193.1` (594 bp) ile 19 standardize *A. phalloides* kaydı (592 bp) aynı haplotip grubunda kalır. 19 *A. phalloides* kaydının 18'i kabul edildi; `PX306931.1` (belirsiz örnek kanıtı) ve `OM859367.1` (*A. karstomyces* taksonomi bekletmesi) incelemede kaldı.
- **Dış QC referansı politikası:** `hold_qc_reference_overlaps()` artık referans rollerini (`qc_only`, `archive_provenance`, `parameter_tuning`, `identification_library`, `evaluation_query`) ayırır. Aynı accession/örnek takma adları (`external_qc_same_specimen_overlap`) ve parametre ayarlama örtüşmeleri (`parameter_tuning_reference_overlap`) incelemede tutulur. Yalnızca `qc_only` referansıyla barkod eşleşmesi (`qc_only_barcode_match`) bağımsız örneği otomatik elemez, uyarı olarak kaydedilir. Tam ITS'te 9 *A. xanthodermus* kaydının QC örtüşme engeli kaldırıldı; ancak korunan *A. xanthodermus* / *A. karstomyces* UNITE SH taksonomi çatışması nedeniyle 0 yeni tam ITS kabulü oluştu (ITS2'de `OR058506.1` *A. muscaria* kurtarıldı: 0 → 1).

**Ölçülen P04-R2 → P04-R3 karşılaştırması (tam ITS, 300 ham kayıt; [ayrıntılı tablo](results/tables/p04r3_comparison.csv)).**

| Tür | Tam ITS aralık (R2 → R3) | Kabul (R2 → R3) | Eski R2 grup | Doğrulanmış örnek (R3) | Benzersiz kabul haplotipi | Belirsiz örnek (temiz ITS) | Kalan taksonomi bekletmesi (toplam / tam ITS) | LOSO uygun (bilinen / görülmemiş) | LOHO uygun | 8 örnek hedef açığı |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| *Agaricus bisporus* | 16 → 16 | 12 → 12 | 6 | **12** | 6 | 1 | 0 / 0 | 12 (9 / 3) | 12 | 0 |
| *Pleurotus ostreatus* | 19 → 19 | 14 → 14 | 10 | **14** | 10 | 0 | 0 / 0 | 14 (6 / 8) | 14 | 0 |
| *Amanita phalloides* | 7 → 26 | 6 → 24 | 4 | **24** | 4 | 1 | 0 / 0 | 24 (22 / 2) | 24 | 0 |
| *Lentinula edodes* | 25 → 25 | 10 → 10 | 6 | **7** | 6 | 9 | 2 / 2 | 7 (2 / 5) | 7 | 1 |
| *Agaricus xanthodermus* | 13 → 14 | 4 → 4 | 4 | **4** | 4 | 1 | 10 / 10 | 4 (0 / 4) | 4 | 4 |
| *Amanita muscaria* | 12 → 12 | 1 → 1 | 1 | **1** | 1 | 2 | 49 / 11 | 0 (uygun değil) | 0 (uygun değil) | 7 |
| **Toplam** | **92 → 112** | **47 → 65** | **31** | **62** | **31** | **14** | **61 / 23** | **61 / 62 (5/6 tür)** | **61 / 62 (5/6 tür)** | **12** |

**Değerlendirme tasarımı (ekip onayı bekleniyor).** `src/data/dataset_split.py` içine deterministik aday fold üreticileri (`build_loso_folds`, `build_loho_folds`) eklendi ve `results/tables/p04r3_evaluation_folds.csv` aday manifesti üretildi (124 satır: 62 LOSO + 62 LOHO).
- **Birincil senaryo (LOSO):** Sorgu örneğinin tüm kayıtları referanstan çıkarılır; farklı doğrulanmış örnekler aynı barkodu paylaşsa bile korunur ve `known_barcode` / `unseen_barcode` ayrı raporlanır. Beş türde 61/62 örnek uygundur; *A. muscaria* tek örnek nedeniyle 0/1 (uygun değil).
- **İkincil senaryo (LOHO):** Sorgunun tüm haplotip kopyaları (sınır standardize eşdeğerleri dahil) ve aynı örneğe bağlı tüm kayıtlar referanstan çıkarılır. Beş türde 61/62 örnek uygundur; *A. muscaria* uygun değildir.
- **FASTA/metadata uyumluluğu:** Uygulama ve filogenetik analiz (P09/P10) onaylı sabit bir `reference.fasta` + `metadata.csv` kullanırken, P13 değerlendirmesi aynı `metadata.csv` üzerinde `p04r3_evaluation_folds.csv` fold manifesti ile dinamik LOSO/LOHO referans listeleri oluşturabilir; sabit 60/20/20 ayrımı LOSO/LOHO ile eşdeğer sunulmaz. Başlangıç NW/SW skorları (`+2/-1/-2`) korunur; eşikler değerlendirme sorgularından bağımsız seçilir.

**Ortak onay durumu (12 Aralık 2026 — güncellendi).**
1. **Onaylandı (Zeynep & Duhan):** Tam ITS birincil marker olarak korunur; tür başına geçici **8–12 doğrulanmış bağımsız biyolojik örnek** hedefi (fazla geçerli örnekleri atmadan), özdeş barkod paylaşan farklı doğrulanmış örneklerin korunması, **LOSO (birincil) + LOHO (ikincil)** değerlendirme protokolü ve *Amanita muscaria* yerine ***Chlorophyllum molybdites*** değişimi (canlı indirme ve QC doğrulamasını geçmesi koşuluyla) ortaklaşa onaylandı.
2. **P04-FINAL'e bırakılan açık işler:** *A. xanthodermus* (`b86f773e`, 8 doğrulanmış örnek) ve *L. edodes* CBS (`MH856832.1`, `MH859349.1`) taksonomi bekletmelerinin nihai değerlendirmesi ve ortak benchmark dosyalarının (`reference.fasta`, `metadata.csv`, onaylı LOSO/LOHO fold manifesti) yayımlanması.

### 18.1 P04-R4 — *Chlorophyllum molybdites* değişim araştırması ve hedefli toplama hazırlığı

- **Bilimsel uygunluk:** *Chlorophyllum molybdites* (G. Mey.) Massee (NCBI Taxonomy `34430`, basionym *Agaricus molybdites*; eski sinonimler *Lepiota morganii*, *Macrolepiota molybdites*) iyi belgelenmiş, klinik literatürde ağır gastrointestinal zehirlenmeye yol açan zehirli bir türdür (Lehmann & Khazan 1992, PMID `1406900`). Ge et al. (2018, *MycoKeys* 32, `PMC5904524`) çok lokuslu filogeni ile *C. molybdites*'i yakın *C. globosum*, *C. hortense*, *C. palaeotropicum* ve *C. pseudoglobosum* türlerinden net biçimde ayırır. Parnmen et al. (2025, `PMC11905836`) dokuz Tayland voucher'ını (`D21`, `SWU-C01`, `D328`, `D357`, `D392`, `D407`, `D449`, `SWU-C02`, `SWU-C03`) zehirli *C. molybdites* olarak doğrular (ana makale metninde GenBank accession numarası yer almadığından uydurulmadı; `voucher_query` olarak kaydedildi).
- **Yayın-öncelikli aday listesi:** `data/p04r4_chlorophyllum_candidates.csv` beş kıtadan (Çin, ABD, İtalya, Tayland, Hindistan, Paraguay, Avustralya) **22 doğrulanmış GenBank ITS accession kökünü** (`MG741985`, `MG741987`, `MG741988`, `MG741992`, `MG741993`, `MG741990`, `MG741991`, `MG741994`, `MG741986`, `MG741984`, `KJ524557`–`KJ524559`, `MT181061`, `KM190077`, `OQ060564`–`OQ060567`, `KP012712`, `MF773607`, `U85303`) ve Study 1'in 9 voucher sorgusunu içerir.
- **Altyapı ve tarihsel arşiv koruması:** `src/data/supplementary_collection.py` önce yayın-öncelikli accession köklerini canlı NCBI sürümlerine çözer ve `data/raw/supplementary/` altına kaydeder. `src/data/preprocessing.py` ve `src/data/dataset_split.py`, orijinal 300 GenBank dosyasının (50 *A. muscaria* dahil) SHA-256 bütünlüğünü korurken değişim sonrası *A. muscaria* kayıtlarını `benchmark_scope = historical_inactive` olarak işaretleyip aktif değerlendirme ve LOSO/LOHO havuzu dışında tutar. `--finalize-replacement` bayrağı, *C. molybdites* canlı QC'de ≥8 doğrulanmış bağımsız örnek sağlamadan `data/species.csv` dosyasını güncellemez.
- **İlk 20 kaydın gerçek QC sonucu (12 Aralık 2026):** Zeynep 20 *C. molybdites* kaydını (0 hata) indirdi ve `.venv/p04r4-itsx` üzerinde ITSx 1.1.3 çalıştırdı (320 dizide 317 mantar tespiti, 0 kimera). `scripts/prepare_data.py` içindeki `UnboundLocalError` (`marker` değişkeni ilk kullanımından sonra tanımlanmıştı) düzeltilip QC çalıştırıldığında **20/20 kaydın tamamının kısmi ITS** olduğu doğrulandı (10 Ge et al. kaydında LSU ve ~10 bp 3' ITS2 eksik; 5 Tayland/Hindistan/Avustralya kaydında SSU ve 5' ITS1 eksik; 5 Paraguay/Hindistan kaydında hem SSU hem LSU eksik). Sonuç: **0 tam ITS, 0 kabul, 0 doğrulanmış örnek**; `--finalize-replacement` koruması `data/species.csv` dosyasını değiştirmedi.
- **Kök neden ve 30 adaylık genişletme düzeltmesi:** 300 kayıtlık arşivde kabul edilen 65/65 kaydın tamamı (%100) başlığında `("small subunit" OR 18S) AND ("large subunit" OR 28S) AND "complete sequence"` taşır; ilk 20 filogenetik makale kaydının hiçbirinde bu yoktu. `data/p04r2_collection_queries.csv` ve `src/data/supplementary_collection.py` bu tam flank filtresiyle güncellendi. Sıradaki yerel adım `--max-per-species 30` (mevcut 20 önbellek + 10 yeni tam flank, voucher destekli aday) ile canlı indirme ve ITSx/QC çalıştırmaktır.
- **P04-FINAL ön taksonomi bulguları (uygulama *C. molybdites* geçişi sonrası):** *L. edodes* CBS kültürleri `MH856832.1` (`CBS:226.51`, kabul edilen `PP923909.1` ile %100 özdeş) ve `MH859349.1` (`CBS:454.69`, %99,85 özdeş, yeni haplotip) yalnızca kaba `Agaricomycetes` UNITE etiketi nedeniyle bekletiliyor (onaylandığında 7 → 9 örnek). *A. xanthodermus* `PP998784.1` ve 7 doğrulanmış voucher (`PZ179932.1`, `PZ179936.1`, `PZ239150.1`–`PZ239153.1`, `PZ454499.1`), Bashir et al. (2021) referansı `KM657923.1` (`LAPAG387`) ile 0 fark (%100) ve *A. karstomyces* tipi `KM657899.1` (`ZRL2011048`) ile 8 fark (%98,77) gösteriyor (onaylandığında 4 → 12 örnek; `OM859367.1` ve `OR676996.1` incelemede kalır).

### 18.2 P04-FINAL — Beş türlük kapsam revizyonu ve nihai veri seti yayını (12 Aralık 2026)

- **30 kayıtlık *Chlorophyllum molybdites* sonucu ve 5 tür kararı:** Tamamlayıcı *C. molybdites* havuzu 30 kayda çıkarıldı (0 indirme hatası, 0 SHA-256 uyuşmazlığı) ve 330 kayıtlık birleşik arşiv üzerinde ITSx 1.1.3 çalıştırıldı (`results/itsx/p04r4.*`, 327 mantar ITS tespiti, 0 kimera). Sonuçta yalnızca **1** doğrulanmış tam ITS örneği (`PZ466444.1`, 667 bp, 1 haplotip; 20 kısmi ret, 9 çözülememiş sınır) elde edildi ve `--finalize-replacement` koruması değişimi reddetti. 25 Aralık teslim takvimini korumak ve bilimsel olarak savunulabilir bir temel oluşturmak amacıyla aktif katalog **beş türe** revize edildi (`data/species.csv`): **3 yenilebilir** (*Agaricus bisporus*, *Pleurotus ostreatus*, *Lentinula edodes*) ve **2 zehirli** (*Agaricus xanthodermus*, *Amanita phalloides*). Hem *A. muscaria* (50 ham dosya) hem *C. molybdites* (30 ham dosya) değiştirilmeden arşivde korunur (`benchmark_scope = historical_inactive`) ve aktif veri seti/fold dosyalarının dışında tutulur. 3+2 kategori dengesizliği çalışma kapsamı sınırlaması olarak belgelenir; proje bir tüketim güvenliği veya zehirlilik tahmin aracı değil, akademik tür tanımlama çalışmasıdır.
- **Çözülen taksonomi bekletmeleri (`resolved_sh_conflict`):** `src/data/preprocessing.py` ve `data/its_taxonomy_evidence.csv` içine yalnızca hakemli voucher ve dizi kanıtıyla UNITE SH uyuşmazlığını çözen, orijinal SH etiketi ile kaynağını `results/tables/taxonomy_review.csv` içinde eksiksiz koruyan `resolved_sh_conflict` kararı eklendi:
  - ***Lentinula edodes* (`7 → 9` doğrulanmış örnek, `6 → 7` haplotip):** Westerdijk CBS kültürleri `MH856832.1` (`CBS:226.51`, `PP923909.1` ile 0/667 bp fark) ve `MH859349.1` (`CBS:454.69 / IFO 8340`, `PV501006.1` ile 1/667 bp fark, ayrı haplotip; Vu et al. 2019, PMID `29955203`) kabul edildi; kaba `Agaricomycetes` UNITE SH etiketi tür çelişkisi değildir.
  - ***Agaricus xanthodermus* (`4 → 12` doğrulanmış örnek, `4 → 5` haplotip):** `PP998784.1` (`HAY-F-007314`) ve aynı 651 bp haplotipi (`hap_b86f773e4665`) paylaşan 7 doğrulanmış bağımsız voucher (`PZ179932.1`, `PZ179936.1`, `PZ239150.1`–`PZ239153.1`, `PZ454499.1`), Bashir et al. (2021) İspanya *A. xanthodermus* voucher'ı `KM657923.1` (`LAPAG387`, `qc_only`) ile **0/651 bp (%100,00)** eşleşip *A. karstomyces* holotipi `KM657899.1` (`ZRL2011048`) ile **8/651 bp (%98,77)** ayrıştığı için kabul edildi. Çözülemeyen `OM859367.1` (`taxonomy_hold`, `LAPAG387`'den 5 fark) ve `OR676996.1` (`specimen_provenance_unresolved`) incelemede bırakıldı.
- **Nihai beş türlük veri seti sayımları ([p04_final_dataset_summary.csv](results/tables/p04_final_dataset_summary.csv)):**

| Tür | Kategori | Ham | Tam ITS | Kabul | Doğrulanmış örnek | Benzersiz haplotip | LOSO uygun (bilinen / görülmemiş) | LOHO uygun | ITS uzunluğu (bp) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| *Agaricus bisporus* | edible | 50 | 16 | 12 | **12** | **6** | 12 (9 / 3) | 12 | 649–672 |
| *Pleurotus ostreatus* | edible | 50 | 19 | 14 | **14** | **10** | 14 (6 / 8) | 14 | 587–634 |
| *Lentinula edodes* | edible | 50 | 25 | 12 | **9** | **7** | 9 (3 / 6) | 9 | 667–668 |
| *Agaricus xanthodermus* | poisonous | 50 | 14 | 12 | **12** | **5** | 12 (8 / 4) | 12 | 651–651 |
| *Amanita phalloides* | poisonous | 50 | 26 | 24 | **24** | **4** | 24 (22 / 2) | 24 | 592–604 |
| **Aktif toplam (5 tür)** | **3 edible / 2 poisonous** | **250** | **100** | **74** | **71** | **32** | **71 (48 / 23)** | **71** | **587–672** |

- **Yayımlanan dosyalar ve çevrimdışı tekrar üretim:**
  - `data/processed/reference.fasta` (71 doğrulanmış örnek, `>sequence_id`, A/C/G/T), `data/processed/metadata.csv` (11 sütunlu ortak şema, `split="reference"`, `region="ITS_full"`), `data/processed/loso_folds.csv` (71 fold), `data/processed/loho_folds.csv` (71 fold), `data/processed/qc_log.csv` (330 kayıt), `results/tables/p04_final_dataset_summary.csv`, `results/tables/p04_final_specimen_haplotype_map.csv`, `results/figures/p04_final_dataset_composition.png` ve arşivlenen `results/itsx/p04r4.*`.
  - Çevrimdışı tekrar üretim komutu: `.\.venv\Scripts\python.exe -m scripts.prepare_data --publish-final` (iki ardışık çalışmada tüm çıktıların SHA-256 özetleri bit-birebir aynıdır).
- **Duhan için entegrasyon rehberi (P05, P11, P13, P14):**
  - Uygulama ve analiz modülleri `data/processed/reference.fasta` + `data/processed/metadata.csv` çiftini mevcut `ReferenceRecord` şemasıyla doğrudan okur (71 kayıt, 5 aktif tür).
  - P13 değerlendirmesinde (NW, SW `+2/-1/-2` ve yerel BLAST+; aynı tam/kısmi sorgularla) hiçbir sorgu filtrelenmemiş tüm `reference.fasta` üzerinde değerlendirilmez; her fold için `loso_folds.csv` (birincil) ve `loho_folds.csv` (ikincil) içindeki `reference_sequence_ids` (`|` ayrılmış) referans alt kümesi dinamik olarak kullanılır. Eşik/parametre seçimi test sorgularından bağımsız tutulur.

### 18.3 P05 — FASTA Reader ve Referans Dizi Yükleme (12 Aralık 2026)

- **Onaylı görev paylaşımı revizyonu:** P05 (FASTA Reader) Duhan'dan Zeynep'e, P12 (Evaluation Metrics) Zeynep'ten Duhan'a devredildi. P06, P07, P08, P09, P10, P11, P13 ve P14 sorumlulukları değiştirilmedi.
- **Oluşturulan dosyalar:** `src/data/fasta_reader.py` ve `tests/test_fasta_reader.py`.
- **Genel API ve doğrulama sözleşmesi (`src/data/fasta_reader.py`):**
  - `read_fasta(path: Path) -> dict[str, str]`: Biopython `SeqIO.parse` ile tekli/çoklu/çok satırlı FASTA dosyalarını okur; dosya varlığı, boş dosya, başlık öncesi metin, boş/bozuk başlık, boş dizi, tekrar eden `sequence_id` ve katı uppercase `A/C/G/T` DNA alfabesini (baz silmeden/değiştirmeden) denetler; deterministik dosya sırasıyla `{sequence_id: sequence}` döndürür.
  - `parse_fasta_text(...)`, `read_query_fasta(...)` ve `normalize_dna_sequence(...)`: kullanıcı sorgusu doğrulamasını (isteğe bağlı IUPAC DNA kontrolüyle) nihai referans kütüphanesinin katı `A/C/G/T` sözleşmesinden ayrı tutar.
  - `load_reference_metadata(metadata_path)` ve `load_reference_records(fasta_path, metadata_path, species_path, *, expected_region="ITS_full", expected_split="reference") -> list[ReferenceRecord]`: `data/processed/reference.fasta` ve `metadata.csv` kayıtlarını `sequence_id` üzerinden birebir eşleştirir; uzunluk (`length_bp`), aktif tür kataloğu (`data/species.csv` üzerinden dinamik; sabit kodlu 5 tür/71 kayıt yok), kategori, `region` ve `split` alanlarını doğrular; özdeş ITS haplotipi paylaşan bağımsız örnekleri silmeden korur ve `src/models.py` içindeki `ReferenceRecord` nesnelerini döndürür.
- **Nihai veri seti yükleme ve test sonuçları:**
  - `load_reference_records()` gerçek veri setinde **71 `ReferenceRecord`** (5 aktif tür: *A. bisporus* 12, *P. ostreatus* 14, *L. edodes* 9, *A. xanthodermus* 12, *A. phalloides* 24; **35 edible / 36 poisonous**; uzunluk aralığı **587–672 bp**) yükledi; *A. muscaria* ve *C. molybdites* dışarıda tutuldu; tüm nihai veri dosyalarının SHA-256 özetleri değişmedi.
  - Tüm test paketi: **76 passed in 0.88s** (59 mevcut + 17 yeni P05 sentetik ve gerçek veri entegrasyon testi).
- **Ortak kullanım örneği (Zeynep P09/P10 ve Duhan P11/P13/P14/P15):**
  ```python
  from pathlib import Path
  from src.data.fasta_reader import load_reference_records, read_fasta

  references = load_reference_records()  # 71 ReferenceRecord (uygulama, P09, P10 için)
  raw_seqs = read_fasta(Path("data/processed/reference.fasta"))
  ```
  *Not: P13 değerlendirmesi (LOSO/LOHO) hiçbir sorguyu filtrelenmemiş 71 kaydın tamamına karşı çalıştırmamalı, `loso_folds.csv` / `loho_folds.csv` içindeki `reference_sequence_ids` listesiyle `references` listesini dinamik filtrelemelidir.*
- **P09 önkoşulları ve Duhan'ın öncelikleri:**
  - P09'un (`build_similarity_matrix`, `build_distance_matrix`) gerçek veri üzerinde tam entegrasyonu için P04 ve P05 artık hazırdır; ancak global hizalama kimliği (`identity_pct`) için Duhan'ın **P06 (Needleman–Wunsch)** ve **P08 (`scoring.py` / Biopython adaptörü)** modülleri gerçek bağımlılık olmaya devam eder.
  - Duhan için önerilen uygulama sırası: **P06 → P07 → P08 → P11 → P12 → P13 / P14**.

## 19. Google Antigravity handover

- **P05 complete (12 December 2026).** Confirmed P04-FINAL baseline (`49dc6ac`, 59 local tests passed by Zeynep), recorded the approved ownership swap (**P05 → Zeynep**, **P12 → Duhan**), implemented `src/data/fasta_reader.py` and `tests/test_fasta_reader.py`, verified loading all 71 finalized `ReferenceRecord` objects (5 active species, 35 edible / 36 poisonous, 587–672 bp) with zero dataset hash changes, and passed **76/76 pytest tests**.
- **Next step for Zeynep:** **P09** (similarity matrix and genetic distance), noting that real integration depends on Duhan's **P06 (NW)** and **P08 (scoring/Biopython validation)** modules.
- **Recommended priorities for Duhan:** **P06 (NW) → P07 (SW) → P08 (scoring & validation) → P11 (species identification) → P12 (evaluation metrics) → P13 / P14**.

## 20. P09 — Global ITS benzerliği ve hizalama temelli uzaklık (19 Aralık 2026)

- **Uygulama.** `build_similarity_matrix(records: list[ReferenceRecord], scoring: ScoringConfig) -> pd.DataFrame` her örnek çiftini ortak Needleman–Wunsch ile bir kez hizalar (+2/−1/−2). Kimlik, eşleşmelerin boşluklar dahil tüm hizalama sütunlarına oranının yüzdesidir. Satır ve sütunlar tür ve dizi kimliğine göre sıralanır. Eşit skorlu hizalamalarda geri izlemenin yön etkisini sabitlemek için küçük dizi kimliği sorgu olur. `build_distance_matrix(similarity: pd.DataFrame) -> pd.DataFrame`, yeniden hizalama yapmadan `1 − kimlik / 100` hesaplar.
- **Sonuç.** A (71 × 71, 2.485 çift) senaryosunda tür içi ortalama %98,76, türler arası ortalama %69,42. İki *Agaricus* türü arasındaki 144 çiftin ortalaması %91,76 (aralık %88,81–92,68). QB044644.1 çıkarıldığında B (70 × 70, 2.415 çift) senaryosunda *P. ostreatus* tür içi ortalaması %94,69'dan %99,37'ye çıktı. A'daki gözlenen aralık örtüşmesi B'de kalktı ve %92,68 ile %96,13 arasında 3,45 yüzde puanlık ayrım oluştu. Bu bulgular mevcut örnekleri betimler. QB044644.1 veri setinde ve ana analizde korunur.
- **Doğrulama.** `python -m scripts.run_analysis` çevrimdışı çalıştı (23,93 sn hizalama, 28,11 sn toplam). Başlangıçta 131 test, sonrasında 142 test geçti. Yerel BLAST+ yürütücüleri bulunmadığından mevcut 3 test her iki çalışmada otomatik atlandı. Veriler ve Duhan'ın deney çıktıları değişmedi. 300 özgün dosyanın SHA-256 özeti manifestle eşleşti. 30 ek dosyanın Git kopyası manifestle eşleşti ve Windows çalışma kopyalarında yalnızca CRLF satır sonu farkı bulundu. [Yöntem, tablolar ve şekiller](docs/genetic_similarity.md)
- **Açık ortak kararlar.** QB044644.1 taksonomisi, uygulamanın identity/coverage/margin eşikleri ve BLAST için sıralama ile filtreleme önceliği ortak incelemede. P09'daki aralıklar uygulama eşiği seçmek için kullanılmaz. P10 öncesinde MAFFT yürütücüsü, girdi ve çıktı yolları ile MSA boşluk politikası doğrulanmalı. P10 p-uzaklığı ayrı MSA'dan hesaplanır. P09 uzaklığı bu ağacın girdisi değildir.

## 21. P10 — Çoklu dizi hizalaması ve filogenetik analiz (19 Aralık 2026)

- **Yöntem.** `python -m scripts.run_phylogeny` resmî Windows MAFFT v7.526 başlatıcısıyla çalıştı. `--auto --nuc --thread 1 --inputorder` iki senaryoda da L-INS-i seçti. `build_msa_distance_matrices(aligned: dict[str, str]) -> tuple[pd.DataFrame, pd.DataFrame]` iki dizide de A/C/G/T bulunan sütunlarda farklı baz oranını ve karşılaştırılan baz sayısını döndürür. `build_nj_tree(distances: pd.DataFrame) -> Tree` ile Biopython köksüz NJ ağacı üretti. Negatif dallar korunur.
- **Sonuç.** A'da 71 örnek, 847 sütun, %26,63 boşluk ve 71 yaprak. QB044644.1 çıkarılıp tekrar hizalanan B'de 70 örnek, 802 sütun, %22,53 boşluk ve 70 yaprak. İki *Agaricus* türü her iki ağaçta ortak bir grup içinde ayrı kümelendi (türler arası ortalama p-uzaklığı 0,07791). QB044644.1, diğer 13 *P. ostreatus* örneğinin dışında uzun bir daldadır. Çıkarılınca tür içi ortalama 0,05391'den 0,00363'e düştü. 33 dizi ve 32 haplotip farkı `hap_80baf9c48aae` grubundaki 592/594 bp ITS sınırından kaynaklanır. Veri ve fold atamaları değişmedi.
- **Doğrulama ve teslim.** Yayımlanan çalıştırma 45,82 sn sürdü. Başlangıçta 142, sonrasında 157 test geçti. Yerel BLAST+ eksikliği nedeniyle mevcut üç test atlandı. Hizalanmış FASTA ve Newick dosyaları `results/trees/`, matrisler ve özetler `results/tables/`, PNG ve SVG şekilleri `results/figures/` altında `p10_` önekiyle yer alır. [P10 kurulum ve sonuçları](docs/phylogenetic_analysis.md)
- **Ortak inceleme.** QB044644.1 taksonomisi ve nihai veri seti üyeliği, tanımlama eşikleri, BLAST sıralama/filtreleme, yerel BLAST+ kurulumu, kalan P14 işleri ve P15–P18 ortak görevleri açıktır. Ağaç tek ITS markerına dayanır ve bu kütüphanedeki ilişkileri betimler.

## 22. P14-R — Bilimsel karar incelemesi ve entegrasyon öncesi denetim (19 Aralık 2026)

- Veri, 71 LOSO ve 71 LOHO fold'u, P09/P10 çıktıları ve mevcut benchmark kanıtları incelendi. **157 test geçti, 0 başarısız, 3 yerel BLAST+ testi atlandı.** Veri, eşikler, uygulama ve deney dosyaları değişmedi. [İnceleme ve karar tablosu](docs/pre_integration_review.md)
- **Ortak onay bekleyen öneriler.** Ana 71 örneği ve 70 örneklik ayrı QB044644.1 duyarlılık analizini koru. 592/594 bp sınır eşdeğerliğini mevcut haplotip grubunda tut. Tam ITS demosunda %95 kimlik, %80 sorgu kapsaması ve yönteme özgü 1 fark eşiğini geçici olarak değerlendir. BLAST için önce sıralama, sonra kazananı eşiklerle denetleme kuralını koru. Uzak NCBI karşılaştırması ve yerel BLAST+ doğrulaması açık.
- **Sonraki ortak adımlar.** P15/P16 açılmadan önce adlandırma eşikleri, kısmi girdi politikası ve isteğe bağlı BLAST erişimi karara bağlanmalı. İmzalı köksüz ağaçlar ve önceden üretilen sonuçlar görüntüleme için hazır. P17/P18 görevleri ve mevcut görev sahipliği korunur.

## 23. P14-FINAL — Veri yayını, tanımlama ve BLAST doğrulaması (19 Aralık 2026)

- **Ortak onay:** QB044644.1 etiket ve köken belirsizliği nedeniyle aktif yayından çıkarıldı. GenBank ve ITSx kanıtı, 71 örnekli tarihsel deneyler ve ayrı 70 örneklik duyarlılık kayıtları korundu. KT003193.1'in 592/594 bp sınır eşdeğerliği ve haplotip grubu korunur.
- **Aktif deneyler:** 70 örnek, 31 haplotip, 32 farklı dizi, 70 LOSO (48 bilinen, 22 görülmemiş barkod) ve 70 LOHO. P09 70 × 70 matrislerinde 2.415 çift (tür içi ortalama kimlik %99,56, türler arası %69,60). P10, 802 sütunlu doğrulanmış MAFFT hizalaması ve 70 yapraklı köksüz NJ ağacı. 24 küçük negatif dal uzunluğu korunur.
- **Tanımlama:** Tam ITS için geçici uygulama eşikleri kimlik %95, sorgu kapsaması %80, fark 1. NW/SW farkı normalize sıra puanı biriminde, BLAST farkı kazanan bit skorunun yüzdesindedir. BLAST önce sıralar, sonra kazananı eşiklerle denetler. P13 fold içi kalibrasyon ve sabit uygulama eşikleri iki ayrı iz olarak raporlanır. Bölüm 7'deki eski statik split ve filtre-önce önerileri bu yayın için geçerli değildir.
- **BLAST:** Yerel BLAST+ 2.17.0+ doğrulandı. Uzak NCBI `core_nt` araması (RID `JD8T0GUF014`) beş temsilci ve QB044644.1 için kayıt altına alındı. Karışık uzak veri tabanı etiketleri QB044644.1'in taksonomisini kesinleştirmez. [Sonuçlar, komutlar ve P15 bağlantıları](docs/final_dataset_and_blast_validation.md)
- **Kabul kontrolü:** Başlangıçta 156 test geçti, MAFFT sürüm çağrısı zaman aşımına uğradı ve 3 BLAST+ testi atlandı. Son çalıştırmada **164 test geçti**, başarısız veya atlanan test yok. Tekrar yayında 11 dosya aynı özetleri verdi ve 330 ham dosya manifestle eşleşti. İki P13 izinde tam uzunlukta her yöntem LOSO ve LOHO'da 70/70 doğru. Tam ve kısmi benchmark sırasıyla 358,09 sn ve 420,96 sn sürdü. Uygulama eşikleri tam ITS demosu içindir. P15 ekip incelemesi sonrası başlatılabilir.

## 24. P15 — Streamlit arayüzü ve NW doğrulaması (20 Aralık 2026)

- **Kısmi sorgu denetimi.** Sabit ayarlı 420 kısmi NW sorgusunun tamamında kimlik %95'in altında, sorgu kapsaması %100. 254 sorguda yalnız kimlik, 166 sorguda hem kimlik hem fark eşiği başarısız. Örnek hizalamalar, 210 parça ve 140 fold referans listesi doğrulandı. Algoritma, eşikler, veri ve deney çıktıları değişmedi. [NW denetimi](docs/nw_partial_query_verification.md)
- **Arayüz.** `app.py` üç sayfa sunar. DNA Identification ham dizi, FASTA ve örnek girdilerini mevcut NW/SW/BLAST+ işlevlerine bağlar. Genetic Analysis aktif referansları ve P09/P10 çıktılarını gösterir. Algorithm Comparison kayıtlı LOSO/LOHO, iç kalibrasyon ve sabit politika sonuçlarını gösterir.
- **Doğrulama ve sonraki adım.** Başlangıçta 164, arayüz testleriyle 168 test geçti. Tarayıcıda üç sayfa, üç analiz sekmesi, gerçek Compare All çalıştırması ve benchmark senaryo değişimi denetlendi. BLAST+ isteğe bağlıdır. MAFFT yalnız yeniden hizalama veya araç testi için gerekir. P16 temiz ortam ve iki ekip üyesinin kurulum doğrulamasını kapsar. [Başlatma ve demo komutları](README.md#run-the-streamlit-demo)

## 25. P16 — Entegrasyon ve yeniden üretilebilirlik (20 Aralık 2026)

- **Temiz kurulum.** `904b148` sürümünün Git arşivinden ayrı bir Windows x64 çalışma kopyası ve yeni Python 3.12.10 sanal ortamı oluşturuldu. BLAST+ 2.17.0+ ve MAFFT 7.526 ile başlangıçta ve son kontrolde **168 test geçti**. Başarısız veya atlanan test yok. Son temiz ortam çalışması 13,53 sn sürdü.
- **Veri ve deneyler.** 300 özgün ve 30 ek GenBank kaydının dosya ve dizi özetleri doğrulandı. Çevrimdışı yayın 11 dosyayı Git ile bayt düzeyinde eşleştirdi. 70 LOSO ve 70 LOHO katı sızıntı açısından doğrulandı. P09'da 2.415 çift, P10'da 802 sütun ve 70 ağaç yaprağı yeniden üretildi. İki benchmark izinde üç yöntemin de tam ITS sonucu her değerlendirme düzeninde 70/70 doğru.
- **Arayüz ve açık kararlar.** Üç sayfa tarayıcıda çalıştı. Ağaç yöntemi göstergesindeki metin kesilmesi giderildi. Gerçek tam ITS örneğini üç yöntem de tanıdı. Aynı kaydın %75, %50 ve %25 parçalarında NW tür atamadı. Sabit izdeki 420 kısmi NW sorgusunun tamamı kimlik eşiğini geçemedi. Tam ITS için geçici eşikler %95 kimlik, %80 kapsam ve 1 marjdır. Ayrı NW kısmi sorgu politikası ekip görüşmesinde kalır.
- **Sonraki adım.** Teknik doğrulama P17 ve P18 hazırlıklarına izin veriyor. Ekip incelemesi ve Duhan'ın kendi Windows ortamındaki kontrolü bekleniyor. P17 ve P18 çalışmaları bu görevde başlatılmadı. [P16 raporu ve Duhan'ın komutları](docs/integration_and_final_testing.md)

## 26. P17 — Akademik teknik rapor ve README (20 Aralık 2026)

- Özgün CENG461 yönergesindeki en az 12 sayfa şartı karşılandı. İngilizce rapor toplam 28 sayfa içerir. Kapak, içindekiler, şekil ve tablo listeleri ve kaynakça dışındaki 23 sayfanın biri özet, 22'si on teknik bölümdür. Raporda 11 şekil, 11 tablo ve 22 doğrulanmış kaynak vardır. [PDF](docs/report/CENG461_Term_Project_Report.pdf) · [Word](docs/report/CENG461_Term_Project_Report.docx)
- Güncel 70 örneklik FASTA ve manifestler, benzerlik matrisleri, ağaç, iki benchmark izi ve dış BLAST kanıtı raporla karşılaştırıldı. Dinamik programlama örnekleri kodla yeniden hesaplandı. Katkılar Git geçmişi ve P05/P12 görev değişimiyle doğrulandı. Son test çalışmasında 168 test geçti, başarısız veya atlanan test yok.
- Word'den üretilen PDF'nin sayfaları, denklemleri, şekil ve tablo başlıkları ve sayfa numaraları denetlendi. README statik veri ayrımıyla ilgili eski ifadeyi kaldırıp güncel LOSO/LOHO akışını, kurulumu, demoyu, tam testleri ve yeniden üretim komutlarını belgeliyor. [README](README.md)
- İki öğrencinin adı ve numarası ders proje listesinden doğrulandı. Öğretim elemanının adı teyit bekliyor. Raporun son ekip onayı, Duhan'ın kendi Windows cihazındaki kontrolü ve ayrı NW kısmi sorgu politikası görüşmesi açık. Rapor ve demo çıktıları P18 hazırlığına temel olabilir. Sunum ve teslim paketi bu görevde hazırlanmadı.

## 27. P17-R — Akademik rapor düzeltmeleri

- Şekil 9'un açıklaması düzeltildi. 70 yapraklı ağaç, mevcut yüksek çözünürlüklü çıktı kullanılarak daha geniş yerleştirildi. Gerçek Streamlit oturumunda alınan Genetic Analysis ekran görüntüsü eklendi. Son bölümlerin sayfa akışı düzenlendi.
- İki birincil ITS çalışması kaynakçaya eklendi. Beş türün taksonomi ve katalog kaynakları somutlaştırıldı. Arşiv manifestleri ve veri kökeni belirtildi. Her kısmi sorgu senaryosunun makro kesinlik ve duyarlılık değerleri kayıtlı benchmark tablolarından alındı.
- Word belgesinden yeni PDF üretildi. İçindekiler, şekil ve tablo listelerinin sayfa numaraları ve görsel düzen denetlendi. Bilimsel kod, veriler, eşikler ve sonuçlar değişmedi. [PDF](docs/report/CENG461_Term_Project_Report.pdf) · [Word](docs/report/CENG461_Term_Project_Report.docx)
- Öğretim elemanının adı, ekip onayı, Duhan'ın bağımsız Windows doğrulaması ve kısmi NW politikası açık. Rapor ekip incelemesinden sonra P18 hazırlığına temel olabilir. P18 kapsamında çalışma yapılmadı.
