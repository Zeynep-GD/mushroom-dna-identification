# Mushroom DNA Identification — Ortak Proje Planı ve Ajan Çalışma Sözleşmesi

**Ders:** CENG461 Bioinformatics | **Grup:** 23 | **Ekip:** Zeynep Gerçekdoğan, Duhan Demir  
**Teslim hedefi:** 25 Aralık 2026 (ekip tarafından belirtilen tarih) | **İç bitirme hedefi:** 23 Aralık 2026  
**Durum:** v1.0 — P01 iskeleti ekip incelemesine hazır. İki bilgisayarda doğrulama bekliyor.

> Bu dosya projenin tek ortak teknik referansıdır. Her ajan, herhangi bir görevde kod yazmadan önce bu dosyayı ve ilgili mevcut kodu okumalıdır. Ortak sözleşmeler ancak iki ekip üyesinin onayıyla değiştirilir.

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
| Veri | Pandas, FASTA, CSV |
| Grafikler | Matplotlib, Seaborn |
| Metrikler | scikit-learn |
| Arayüz | Streamlit (tek uygulama) |
| Test | pytest |
| Sürüm kontrolü | Git/GitHub; main, zeynep, duhan |
| Dil standardı | İngilizce dosya/fonksiyon/değişken adları, UI ve README; İngilizce rapor önerisi, hoca dil şartı belirtmemiştir. Plan Türkçe. |

`requirements.txt` ortak bağımlılık listesidir: biopython, numpy, pandas, matplotlib, seaborn, scikit-learn, streamlit, pytest. Sürümler P01'de her iki bilgisayarda doğrulandıktan sonra sabitlenir. Yeni bağımlılık ortak onay gerektirir. Biopython hızlandırılmış hizalaması kullanılacaksa deneylerde uygulama türü açıkça belirtilir; kendi algoritmalarımızın testleri ve demosu korunur.

## 3. Veri planı

- Ana kaynak: NCBI GenBank ([Nucleotide](https://www.ncbi.nlm.nih.gov/nuccore/)); öncelik güvenilir/voucher bilgili tam ITS kayıtları. Destekleyici kaynak: [UNITE](https://unite.ut.ee/). İki kaynak, tek bir ortak veri koleksiyonuna birleştirilir. UNITE'dan alınan kayıtlar ve/veya doğrulamalar ayrı izlenir; aynı kayıt iki kere sayılmaz.
- Önerilen 6 tür: *Agaricus bisporus*, *Pleurotus ostreatus*, *Amanita caesarea*, *Amanita phalloides*, *Agaricus xanthodermus*, *Omphalotus olearius*. İlk üçü ve son üçü araştırma kapsamında literatür etiketi adaylarıdır. P02'de bilimsel kaynak, güncel taksonomi ve veri uygunluğu kontrol edilmeden kesinleştirilmez.
- Hedef: tür başına 30 uygun kayıt, toplam 180. Kalite sayının önündedir. Dengeli ve yeterli bağımsız örnek bulunmazsa ortak onayla tür/sayı değiştirilir. Veri bulunmuş gibi davranılmaz.
- Aynı bölge: mümkün olduğunca tam ITS1–5.8S–ITS2; flanking bölgeleri, yönü (reverse complement gerekirse), uzunluk ve belirsiz baz oranı kontrol edilir. Kesin kalite eşikleri P04'te gerekçelendirilip `config.py` ve veri hazırlama kaydında tutulur. Başlangıç hedefi A/C/G/T karakterlerinden oluşan temiz diziler; belirsiz karakterli kayıtlar raporlanarak elenir. Yapay diziler gerçek veri olarak kullanılmaz.
- Ham dosyalar değişmez. Kaynak, erişim tarihi, accession sürümü, voucher/örnek bilgisi, eleme gerekçesi saklanır. NCBI/UNITE verisinin kullanım ve atıf koşulları kontrol edilir. API e-posta/anahtarları ortam değişkeni ile alınır, repoya yazılmaz.
- Tekrarlanan kayıtlar, aynı biyolojik örnek ve birebir aynı diziler split'ler arasında paylaşılmaz. Aynı dizinin farklı tür etiketiyle kaydedilmesi durumunda otomatik etiket seçilmez; kayıtlar ayrı incelemeye alınır. Veri sızıntısı kontrolü yapılır.
- Tür bazında mümkün olduğunca dengeli, gruplu ve seed=42 ile tekrar üretilebilir %60 reference / %20 validation / %20 test ayrımı. Bölme aynı biyolojik örneği/özdeş diziyi ayırmaz; gerçekleşen oran ve sınıf dağılımı kaydedilir. Test seti eşik seçmek için kullanılmaz.
- Veriyi ve deneyleri çevrimdışı yeniden çalıştırabilmek için küçük temiz veri seti, kaynak manifesti ve split dosyaları (dağıtım izinleri uygunsa) repoda tutulur; aksi halde deterministik indirme talimatı ve accession listesi teslim edilir.

### 3.1 Ortak veri sözleşmesi

`data/processed/metadata.csv` (UTF-8, header zorunlu):

```csv
sequence_id,accession,source,species,category,length_bp,voucher_id,region,source_url,retrieved_at,split
```

- `sequence_id`: proje içinde benzersiz, boşluksuz, örn. `ncbi_KF848691.1`; UNITE için `unite_` öneki. FASTA record.id ile birebir eşleşir.
- `species`: bilimsel iki parçalı ad, örn. `Agaricus bisporus`; `category`: `edible` / `poisonous` (kaynaklı literatür etiketi, tüketim önerisi değildir); `source`: `ncbi` / `unite`.
- `length_bp`: temiz dizinin uzunluğu; `region`: `ITS_full`; `retrieved_at`: ISO tarih; voucher bilinmiyorsa boş bırakılır. `split`: `reference`, `validation`, `test`.
- FASTA başlığı yalnızca `>sequence_id`; dizi uppercase A/C/G/T, boşluk ve gap içermez. Tür etiketi yalnızca metadata'da bulunur.
- `data/raw/manifest.csv`: ham kaynak kayıtları; `data/processed/qc_log.csv`: sequence_id, status, reason ve gerektiğinde dönüşüm bilgisi. `data/species.csv`: species, category, taxonomy_source_url, category_source_url.
- `reference.fasta`, `validation.fasta`, `test.fasta` birlikte temiz veri setini oluşturur; metadata ile tutarlılık test edilir. Tür tanımlama referans olarak yalnız `reference.fasta` kullanır.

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
│   │   └── species_identifier.py # Referans karşılaştırma, ranking, ret
│   ├── analysis/
│   │   ├── similarity_matrix.py  # Pairwise identity matrisi
│   │   ├── genetic_distance.py    # Uzaklık matrisi
│   │   └── phylogenetic_tree.py   # NJ ağacı ve Newick çıktısı
│   ├── evaluation/
│   │   ├── metrics.py            # Sınıflandırma metrikleri
│   │   └── visualization.py      # Confusion matrix ve sonuç grafikleri
│   └── ui/
│       ├── analysis_views.py     # Dataset, matrix, tree, evaluation ekranları
│       └── identification_views.py # Alignment ve identification ekranları
├── scripts/
│   ├── prepare_data.py           # Veri hazırlama komut giriş noktası
│   └── run_analysis.py           # Matris/ağaç üretme giriş noktası
├── experiments/
│   ├── alignment_comparison.py   # NW/SW ve Biopython doğruluk/süre testi
│   ├── identification_benchmark.py # Validation + bağımsız test deneyleri
│   ├── partial_sequence_test.py  # %100/75/50/25 dizi deneyi
│   └── blast_comparison.py       # BLAST sonuçlarının karşılaştırma tablosu
├── tests/
│   ├── test_initialization.py    # P01 smoke testi
│   ├── test_fasta_reader.py
│   ├── test_preprocessing.py
│   ├── test_dataset_split.py
│   ├── test_alignment.py
│   ├── test_identification.py
│   └── test_analysis.py
├── results/
│   ├── tables/                   # CSV metrikler, tahminler, matrisler
│   ├── figures/                  # PNG/SVG grafikler
│   └── trees/                    # Newick ağaçları
└── docs/
    ├── decisions.md              # Ortak kararlar ve değişiklik gerekçesi
    ├── report/                   # Teknik rapor
    └── presentation/             # Sunum ve demo akışı
```

Her Python paket klasörüne (src ve alt paketleri, scripts, experiments) `__init__.py` eklenir. Import standardı `from src... import ...`; komutlar kök dizinden çalışır. `Path(__file__)` üzerinden proje kökü bulunur; kişisel mutlak yollar kullanılmaz. `app.py` yalnız UI ve servis çağrısı yapar, algoritma içermez. Tek uygulama, tek veri şeması, tek config kullanılır; paralel `main.py`, farklı `app.py`, ayrı algoritma kopyaları oluşturulmaz.

## 5. Ortak kod sözleşmesi (P01'de birlikte oluşturulur)

Aşağıdaki veri tipleri P01'de `src/models.py` içinde standart `dataclasses.dataclass` ile tanımlanır. Fonksiyon imzaları sonraki görevler için sözleşmedir. Her modül bu sözleşmeyi kullanır.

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
# Duhan
read_fasta(path: Path) -> dict[str, str]
needleman_wunsch(query: str, reference: str, scoring: ScoringConfig) -> AlignmentResult
smith_waterman(query: str, reference: str, scoring: ScoringConfig) -> AlignmentResult
identify_species(query: str, references: list[ReferenceRecord], algorithm: str,
                 scoring: ScoringConfig, min_identity_pct: float,
                 min_query_coverage_pct: float, min_margin: float) -> IdentificationResult

# Zeynep
build_similarity_matrix(records: list[ReferenceRecord], scoring: ScoringConfig) -> pd.DataFrame
build_distance_matrix(similarity: pd.DataFrame) -> pd.DataFrame
build_nj_tree(distances: pd.DataFrame) -> Tree
calculate_metrics(y_true: list[str], y_pred: list[str]) -> dict
```

- Duhan `fasta_reader.py` içinde ortak FASTA okuma fonksiyonunu sağlar; Zeynep preprocessing ve split modüllerinde aynı fonksiyonu kullanır. Zeynep `species.csv`, metadata ve split sözleşmesini sağlar. Birbirini beklemeden küçük sentetik test fixture'ları ile geliştirme yapılabilir; fixture'lar açıkça test amaçlıdır.
- Girdi DNA'sı uppercase A/C/G/T, boş değil. NW ve SW doğrusal gap cezası kullanır; başlangıç parametreleri +2/-1/-2. Eşit DP puanında traceback önceliği diagonal > up > left; SW maksimum hücre eşitliğinde ilk row-major hücre. SW sıfır hizalamada boş hizalama, score=0, identity/coverage=0 döndürür. Boş/geçersiz girdi `ValueError` üretir.
- Identity = matches / alignment column count * 100; gap ve mismatch kolonları paydaya dahildir. Coverage = hizalanan sorgu/referans span'ı (end-start) / özgün dizi uzunluğu * 100. Global hizalamada span coverage %100'dür; bu, her bazın eşleştiği anlamına gelmez. NW/SW ham skorları farklı dizi uzunlukları arasında tek başına karşılaştırılmaz.
- Tanımlama: her referansı hizala; `rank_score = identity_pct * query_coverage_pct / 100`. Tür başına en yüksek rank_score'lu kayıt tutulur. Eşitlikte score, sonra sequence_id ile deterministik sıralama; farklı türlerin eşit ya da çok yakın skoru varsa ambiguous. En iyi hit kimlik/coverage eşiğini karşılamıyorsa unknown. İki tür arasındaki rank_score farkı `min_margin` altında/eşitse ambiguous. Eşikler validation setiyle belirlenir, test öncesi dondurulur; hazır evrensel ITS eşiği varsayılmaz. Kısmi diziler ayrı deney olarak değerlendirilir. Bu kural önceden seçilen başlangıç yaklaşımıdır, validation kanıtıyla değiştirilebilir.
- Uzaklık = 1 - global identity_pct / 100. Matris simetrik, köşegen identity 100 / distance 0. Temsilci diziler reference setten deterministik seçilir (örn. her türün kendi içindeki ortalama global identity'si en yüksek kayıt; eşitlik sequence_id). Uzaklık tabanlı NJ ağacı keşifsel ITS ilişkisi olarak yorumlanır, kesin tür filogenisi değildir. Zaman ve kurulum uygunsa çoklu dizi hizalaması (MSA) ile ek ağaç üretilir ve yöntem ayrı açıklanır. NJ için Biopython kullanılabilir.
- Metrics: sınıf bazında ve macro precision/recall/F1, accuracy, confusion matrix, süre; unknown/ambiguous tahminleri bilinen test türlerinde hata olarak sayılır ve ayrı raporlanır. Macro metrikler hedef türler üzerinde hesaplanır. Tüm sonuçlar 0..1, UI yüzdelik gösterim uygulayabilir.
- Sonuç CSV sözleşmesi: `predictions.csv`: sequence_id,true_species,predicted_species,status,algorithm,identity_pct,query_coverage_pct,rank_score,runtime_ms. Unknown/ambiguous için predicted_species alanı ilgili durum etiketi olur. `benchmark_metrics.csv`: algorithm,scenario,n_samples,accuracy,macro_precision,macro_recall,macro_f1,mean_runtime_ms. Farklı deney çıktıları birbirinin üzerine yazılmaz; senaryo/algoritma bilgisi korunur.

## 6. Görev listesi ve kabul kriterleri

Durumlar: `[ ]` başlamadı, `[x]` tamamlandı (test ve çıktı ile). P01 sonrası ekip kendi görevini günceller. Efor tahminleri yalnız iş yükü dengeleme içindir; kesin süre değildir.

| Durum | ID | Sorumlu | Görev / somut teslim | Bağımlılık | Tahmini efor |
|---|---|---|---|---|---|
| [~] | P01 | Ortak | Repo, venv, paket iskeleti, config, modeller ve bu plan; iki bilgisayarda import/pytest smoke test | — | 2–3 s/kişi |
| [ ] | P02 | Zeynep | 6 tür ve ITS araştırması; `species.csv` kaynakları ve veri uygunluğu | P01 | 2–3 s |
| [ ] | P03 | Zeynep | NCBI indirme, UNITE araştırma/veri veya doğrulama, ham manifest | P02 | 4–6 s |
| [ ] | P04 | Zeynep | QC, orientation/duplicate kontrolü, split, metadata; veri testleri ve sayım tablosu | P03,P05 | 4–6 s |
| [ ] | P05 | Duhan | FASTA okuma, geçersiz giriş kontrolü; pytest fixture/test | P01 | 2–3 s |
| [ ] | P06 | Duhan | NW skor matrisi + traceback; elle hesaplanmış örneklerle test | P01 | 4–5 s |
| [ ] | P07 | Duhan | SW skor matrisi + traceback; sıfır/kısmi eşleşme testleri | P01 | 4–5 s |
| [ ] | P08 | Duhan | scoring.py, Biopython adapter, NW/SW score doğrulama ve süre ölçümü | P06,P07 | 3–4 s |
| [ ] | P09 | Zeynep | Global similarity, within/between tür analizi ve distance CSV/heatmap | P04,P08 | 3–4 s |
| [ ] | P10 | Zeynep | NJ ağaç, temsilci seçim kuralı, Newick ve görsel; sınırlama notları | P09 | 3–4 s |
| [ ] | P11 | Duhan | Reference ranking, top türler, unknown/ambiguous, tanımlama testleri | P05,P08; gerçek veri P04 | 4–5 s |
| [ ] | P12 | Zeynep | Accuracy/macro precision/recall/F1 ve confusion matrix; benchmark sonuçlarını doğrula | P04,P11 | 3–4 s |
| [ ] | P13 | Duhan | NW/SW karşılaştırma scriptleri, validation eşikleri, tam/kısmi test tahminleri, süre CSV | P04,P11,P12 (metrik arayüzü) | 4–5 s |
| [ ] | P14 | Ortak | Seçilmiş test dizilerinde BLAST karşılaştırması, database/tarih/hit kayıtları; bağımsız doğrulama olmadığını belirt | P04,P11 | 1–2 s/kişi |
| [ ] | P15 | Ortak | Streamlit: Zeynep analysis_views; Duhan identification_views; app.py tek giriş | P09–P13 | 3–4 s/kişi |
| [ ] | P16 | Ortak | Entegrasyon, temiz kurulum, gerçek örnek + hatalı input + belirsiz tür testleri | P14,P15 | 2–3 s/kişi |
| [ ] | P17 | Ortak | ≥12 sayfa rapor, README, atıflar ve bireysel katkı; Zeynep veri/ağaç/metrik, Duhan algoritmalar/tanımlama/deney yöntemleri | P01–P16 (paralel taslak) | 4–5 s/kişi |
| [ ] | P18 | Ortak | ≥10 dk demo dahil sunum + 5 dk Q&A; teslim paketi kontrolü ve karşılıklı prova | P16,P17 | 2–3 s/kişi |

`[~]` inceleme veya doğrulama bekleyen görevleri gösterir.

Bireysel efor tahmini: Zeynep 19–27 saat; Duhan 21–27 saat. İkisi de 6 bireysel + 6 ortak görev alır. Veri toplama beklenenden zorlaşırsa Duhan P03/P04'e destek olur; algoritma veya deney gecikirse Zeynep test/benchmark'a destek olur. İki öğrenci de tüm algoritma ve sonuçların temel mantığını öğrenir.

## 7. Deney ve teslim kabul kriterleri

1. NW/SW: küçük elle hesaplanan örnekler, özdeş dizi, mismatch, gap, farklı uzunluk, SW sıfır, geçersiz girdi ve Biopython optimum skor karşılaştırması. Skorlar aynı scoring parametreleriyle kontrol edilir. Birden fazla optimal hizalama olabileceği açıklanır.
2. Sınıflandırma: validation ile eşikler seçilir; test seti en son bir kez nihai karşılaştırma için kullanılır. Her iki algoritma aynı split ve parametrelerle değerlendirilir. Accuracy, macro precision, recall, F1, confusion matrix ve süre gerçek sonuçlarla üretilir.
3. Kısmi dizi: sabit seed ile test dizilerinin %100, %75, %50, %25'lik parçaları seçilir; yöntem ve kesim konumu kaydedilir. Aynı parçalar her iki algoritmaya verilir. Sonuçlar senaryo bazında raporlanır.
4. BLAST: az sayıda test örneğinin karşılaştırması; kendi accession'ının veya aynı örneğin BLAST veri tabanında bulunabileceği açıkça belirtilir. BLAST farklı referans havuzu kullandığı için adil hız/accuracy benchmark'ı sayılmaz.
5. İsteğe bağlı: referansta olmayan türlerle unknown değerlendirmesi. Eşiklerin gerçek unknown performansını ölçmek için ayrı doğrulama ve test outgroup örnekleri gerekir. Bu yapı yoksa open-set başarısı iddia edilmez.
6. UI: FASTA veya düz DNA girişi, algoritma seçimi, top matches, alignment/identity/coverage, veri görünümü, matrix/tree ve evaluation ekranı. Uygulama gerçek veriyle çevrimdışı demo yapabilmeli. Tür adı önerisi güvenli tüketim kararı değildir uyarısı görünür.
7. Test çıktıları, grafikler ve tablolar yalnız çalıştırılmış gerçek deneylerden üretilir. Başarısızlıklar ve sınırlamalar saklanır; başarı hedefi uydurulmaz. Rapor ve arayüz sayıları aynı CSV çıktılarından alınır.

## 8. Çalışma takvimi

| Tarih | Zeynep | Duhan | Ortak kontrol |
|---|---|---|---|
| 10–11 Aralık | P02 başlangıç | P05 başlangıç | P01, sözleşmeleri onayla |
| 12–14 Aralık | P02–P03 | P05–P07 | Veri uygunluğu ve algoritma smoke test |
| 15–16 Aralık | P04 | P08 | Veri/split ve alignment sözleşmesi entegrasyonu |
| 17–18 Aralık | P09 | P11 | İlk tür tanımlama, matris |
| 19–20 Aralık | P10–P12 | P13 | Validation, parametreleri dondur, test deneyleri |
| 21 Aralık | P15 analysis views | P15 identification views | P14, P15 |
| 22–23 Aralık | P17 rapor bölümleri | P17 rapor bölümleri | P16–P18, iç bitirme |
| 24 Aralık | Son kontrol | Son kontrol | Demo provası, temiz ortam testi |
| 25 Aralık | Teslim | Teslim | Son teslim paketi |

Rapor taslağı 12 Aralık'tan itibaren paralel yazılır. Sunum sırası/saati doğrulanınca plan gerektiğinde öne çekilir.

## 9. Git ve ajan çalışma kuralları

- `main` yalnız birleşmiş ve çalışan kod içindir. `zeynep` ve `duhan` çalışma dalları; görev dalı gerekiyorsa `zeynep/p03-data-collection` gibi adlandırılır. Ortak P01 önce `main`'e birleşir, sonra iki çalışma dalı aynı commit'ten açılır.
- Her görev öncesinde main'deki güncel plan, modeller, config ve ilgili modüller okunur; son main değişiklikleri çalışma dalına alınır. Kişisel dalda çalışılır. Aynı dosyayı iki kişi eş zamanlı değiştirmez. Ortak dosyaların (models.py, config.py, requirements.txt, app.py, PROJECT_PLAN.md) değişikliği önce koordine edilir.
- Ajan bir görevde yalnız ilgili dosyalara dokunur. Var olan mimariyi değiştirmez, paralel klasör veya alternatif uygulama üretmez, diğer üyenin kodunu izinsiz silmez. Sözleşme yetersizse `docs/decisions.md` için değişiklik önerir, sessizce şema/imza değiştirmez.
- Her görev sonunda: değişen dosyalar, çalışma komutları, test sonuçları, üretilen çıktı, eksikler ve entegrasyon notu kısa biçimde raporlanır. Gerçekten çalıştırılmayan komuta passed denmez. Açıkça TODO olarak bırakılır.
- Commit örneği: `feat(P06): implement global alignment`; PR başlığı görev ID'sini içerir. Diğer üye değişikliği ve testleri gözden geçirir, ardından main'e merge edilir. `git push --force` kullanılmaz.
- Kaynaklardan alınan kod ve yöntemler referans gösterilir. Gizli anahtar/e-posta kimlik bilgisi, `.venv`, `__pycache__`, yerel IDE/geçici dosyalar commit edilmez. Gerekli küçük veri/sonuç dosyaları paylaşım koşulları uygunsa takip edilir.
- Test komutu (repo kökünden): `python -m pytest -q`. Arayüz: `python -m streamlit run app.py`. P01'de smoke test, sonrasında gerçek modül testleri eklenir.

### Kalıcı geliştirme ve okunabilirlik kuralları

- Kod, lisans düzeyindeki bir bilgisayar mühendisliği projesine uygun karmaşıklıkta olmalıdır. Her iki öğrenci de temel uygulama kararlarını, algoritmaları ve sonuçları sunumda açıklayabilmelidir.
- Modülleri sorumluluklarına göre ayır. Okunabilirliği, doğruluğu ve bakımı koruyan açık Python kodu yaz. Gereksiz katmanlardan, tasarım kalıplarından, kalıtım hiyerarşilerinden, soyut sınıflardan, bağımlılık enjeksiyonu çatılarından ve açıklaması güç dil tekniklerinden kaçın.
- İngilizce, anlamlı dosya, sınıf, fonksiyon ve değişken adları kullan. Uygun yerlerde doğrudan fonksiyonlar ve standart Python dataclass'ları kullan. Nesne yönelimli tasarımı somut bir fayda sağladığında seç.
- Ortak arayüzlerde ve önemli fonksiyonlarda tip ipuçları kullan. Kısa docstring'ler ekle. Yorumlarda önemli kararların gerekçesini ve koddan hemen anlaşılmayan davranışları açıkla.
- Kullanılan dış kaynakları kaydet. Ekibin yazdığı algoritma ve kodu kütüphanelerin sağladığı işlevlerden ayırt edilebilecek şekilde belgele.

### Ajan için başlangıç promptu

> Önce kökteki PROJECT_PLAN.md dosyasını, docs/decisions.md ve ilgili mevcut kodu oku. Ben [Zeynep/Duhan], görevim [PXX]. Sadece bu görevin kapsamındaki dosyalarda çalış. Ortak veri şemasına, fonksiyon imzalarına, paket yapısına, config'e ve Git kurallarına uy. Başka görevleri kendiliğinden başlatma veya alternatif mimari kurma. Testleri çalıştır; değişiklikleri, gerçek çıktıları ve eksikleri bildir. Ortak sözleşmeyi değiştirmek gerekirse gerekçeli öneri sun; onay olmadan değiştirme.

## 10. İlk kurulum ve hedef komutlar

PowerShell, repo kökünden:

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
python -m pytest -q
python -m streamlit run app.py
```

Sonraki görevlerde aşağıdaki giriş noktaları oluşturulacaktır. Henüz çalışır oldukları iddia edilmez:

```powershell
python -m scripts.prepare_data
python -m scripts.run_analysis
python -m experiments.alignment_comparison
python -m experiments.identification_benchmark
python -m experiments.partial_sequence_test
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
