# Rapor ve sunum için değişiklik notları (Zeynep için)

Son güncelleme: 21 Aralık 2026. Yöntem ayrıntısı: [evaluation_v2.md](evaluation_v2.md).
Tablolar `results/tables/evaluation_v2/`, grafikler `results/figures/evaluation_v2/`.
Hazır cümleler rapor İngilizce olduğu için İngilizce yazıldı.

## 1. Kısa özet

- NW, SW ve BLAST+ kodu ve puanlaması **değişmedi**. Yalnız karar politikası değişti.
- Eski 420'lik benchmark ve tüm eski sonuçlar aynen duruyor (95/80/1).
- Yeni politika bağımsız testte bilinmeyen türe yanlış ad vermeyi azalttı, ama
  **%5 hedefine ulaşamadı**. Raporda bu açıkça yazılmalı.

## 2. Yeni karar politikası

| Yöntem | Identity | Coverage | Margin | Minimum uzunluk |
| --- | --- | --- | --- | --- |
| Eski (hepsi) | 95 | 80 | 1 | yok |
| NW | 95 | 80 | 1 | 50 bp |
| SW | 96.5 | 80 | 1.5 puan | 50 bp |
| BLAST+ | 96.5 | 80 | %7.5 bit-score farkı | 50 bp |

50 bp altında kalibrasyon verisi olmadığı için ad verilmiyor. Deneyler %5 hedefi için
daha uzun bir alt sınır gerektirmedi.

### Margin birimi yönteme göre farklıdır

Margin sütunundaki sayılar birbiriyle **karşılaştırılamaz**:

- **NW ve SW:** en iyi iki *türün* rank score farkı, puan olarak.
  `rank score = identity × query coverage / 100`; margin = `s1 − s2`.
- **BLAST+:** en iyi iki türün bit-score farkının birinci türün skoruna oranı;
  margin = `100 × (b1 − b2) / b1`. Ham bit score sorgu uzadıkça büyüdüğü için oran
  kullanılır.

Üç yöntemde de margin eşikten *kesin büyük* olmalıdır. İkinci tür hiç yoksa (BLAST+
tek türe hit verirse) her margin geçilir. Eski politikadaki "1" de NW/SW için 1 puan,
BLAST+ için %1'dir. Arayüzde Custom seçilirse girilen tek sayı her yöntemde kendi
birimiyle uygulanır.

Ready text:

> The margin is measured differently by method. For NW and SW it is the difference
> in rank score (identity × query coverage / 100) between the two best species, in
> points. For BLAST+ it is the bit-score lead of the best species as a percentage of
> its own bit score. The BLAST+ value of 7.5 therefore must not be compared with the
> SW value of 1.5.

## 3. Bağımsız test (eşik seçiminde kullanılmayan 95 GenBank kaydı)

40 kayıt kütüphanedeki beş türden, 55 kayıt kütüphanede olmayan 12 türden. Her kayıt
tam ITS ve 12 parça (%25, %50, %75; baş, orta, son, sabit tohum) olarak sorgulandı.

**1.235 sorgu, 1.235 bağımsız biyolojik kayıt değildir.** Sorgular 95 kayıttan
türetildi (95 × 13 = 1.235; 40 kayıt → 520, 55 kayıt → 715). Aynı kaydın parçaları
birbiriyle ilişkilidir. Raporda örneklem büyüklüğü olarak **95 kayıt** verilmeli;
520 ve 715 "sorgu" olarak adlandırılmalı. Sorgu sayısına dayanarak istatistiksel
anlamlılık iddia edilmemeli.

Tüm sorgular üzerinden ham sayılar:

| Yöntem / politika | Bilinen: doğru (520) | Bilinen: yanlış tür | Dış: yanlış kabul (715) | Dış: AMBIGUOUS | Dış: doğru ret (UNKNOWN + AMBIGUOUS) |
| --- | --- | --- | --- | --- | --- |
| NW eski = yeni | 39 | 0 | 11 (%1.5) | 0 | 704 |
| SW eski | 512 | 0 | 208 (%29.1) | 27 | 507 |
| SW yeni | 501 | 0 | 160 (%22.4) | 26 | 555 |
| BLAST eski | 513 | 0 | 229 (%32.0) | 15 | 486 |
| BLAST yeni | 499 | 0 | 140 (%19.6) | 43 | 575 |

NW'nin düşük yanlış kabulü bir üstünlük değildir: bilinen türlerin parçalarını da
tamamen reddediyor (480 sorguda 0 doğru).

Tam ITS / parça ayrımı (her tür eşit ağırlıklı):

| Ölçü | SW eski → yeni | BLAST eski → yeni |
| --- | --- | --- |
| Bilinen, tam ITS doğru | %97.5 → %97.5 | %97.5 → %97.5 |
| Bilinen, parça doğru | %98.5 → %96.2 | %98.8 → %95.8 |
| Dış, tam ITS yanlış kabul | %25.0 → %16.7 | %25.0 → %16.7 |
| Dış, parça yanlış kabul | %34.6 → %24.3 | %37.6 → %21.6 |

NW tam ITS: bilinen %97.5, dış yanlış kabul %25.0 (eski ve yeni aynı).

Dikkat: yüzdeler her türe eşit ağırlık verir, sayılar ise ham sayımdır. CSV'deki
`wilson_low/high` aralığı ham sayıma aittir (ör. SW yeni, dış tam ITS: ağırlıklı
%16.7; ham 10/55 = %18.2, Wilson %10.2–30.3). `low95/high95` ağırlıklı orana ait
bootstrap aralığıdır.

Ready text:

> On 95 GenBank records that played no part in threshold selection, the calibrated
> policy lowered the false acceptance of outside species from 29.1% to 22.4% (SW)
> and from 32.0% to 19.6% (BLAST+) of 715 queries derived from 55 records (full ITS
> and fragments; not independent observations), while correct identification of
> library species fell from 512 to 501 and from 513 to 499 of 520 queries derived
> from 40 records. No
> library-species query was given a wrong name. The 5% target was not reached.

## 4. Yanlış kabul nereden geliyor

| Dış tür | Durum (yeni politika) |
| --- | --- |
| *Pleurotus eryngii* → *P. ostreatus* | Neredeyse her sorguda (SW %98, BLAST %97). Tam ITS identity %97.8–98.1 |
| *Pleurotus pulmonarius* → *P. ostreatus* | SW %71, BLAST %55. Tam ITS identity %96.9–97.3 |
| *Amanita verna*, *A. virosa* → *A. phalloides* | Yalnız parçalarda (%20–46). Tam ITS %91–93 ile reddediliyor |
| *Lentinula novae-zelandiae* → *L. edodes* | %38 (tek kayıt) |
| Farklı cinsler (*Boletus*, *Galerina*) | Neredeyse hiç; tek istisna: bir *Galerina marginata* parçası BLAST'ta *P. ostreatus* |

Son satır önemli: ölümcül bir türün parçası yenilebilir tür adı aldı (eski politikada
da oluyor). Uygulama tüketim güvenliği belirlemez uyarısı korunmalı.

Ready text:

> Almost all false acceptances involve a congener of a library species. Full-length
> ITS of *Pleurotus eryngii* was 97.8–98.1% identical to the *P. ostreatus*
> references, above the 96.5% identity threshold. A name therefore means "closest
> match in this five-species library", not confirmed species.

Not: Bu test örnekleminde genuine *P. ostreatus* tam ITS'leri en az %98.6 idi; yani
%98.5 gibi bir eşik bu iki grubu ayırırdı. Bunu **kullanmadık**, çünkü test sonucuna
bakarak eşik seçmek testi geçersiz kılar; ayrıca tüm türlere uygulanırsa kütüphanedeki
bazı gerçek *A. bisporus* sorgularını (en düşük %96.6) reddeder. Gelecek çalışma olarak
yazılabilir.

## 5. Kalibrasyon neden bunu öngöremedi

Kalibrasyondaki tek yakın tür çifti iki *Agaricus* türüydü. Bunlardan biri seçim
dışında bırakılınca eşik 86–87.5'e iniyor ve dışarıda kalan tür neredeyse tamamen
kardeş türe atanıyor. Yani %96.5 eşiği tek bir çifte dayanıyor. Kalibrasyondaki
"%5 sağlandı" sonucu (SW %4.3, BLAST %4.0) bağımsız testte tekrarlanmadı. Ayrıca
kalibrasyonda havuzlanmış değer %5'in altında olsa da bazı tek uzunluklarda üstünde
(ör. SW'de tür çıkarılınca 100 bp'de 46/210 sorgu; ağırlıklı %24).

## 6. Yeni politikanın bedeli ve diğer dayanıklılık deneyleri

Kütüphane tam ITS dizilerine kontrollü hata eklendi (substitution, insertion, deletion;
3 tohum). Bilinen türün doğru adlandırılma oranı (üç hata türünün ortalaması):

| Hata oranı | %0.5 | %1 | %2 | %3 | %5 |
| --- | --- | --- | --- | --- | --- |
| SW eski | 100 | 100 | 97.0 | 94.4 | 29.6 |
| SW yeni | 96.7 | 96.7 | 91.7 | 80.1 | 0 |
| BLAST eski | 100 | 100 | 97.0 | 94.4 | 12.4 |
| BLAST yeni | 96.7 | 96.1 | 91.7 | 75.1 | 0 |
| NW (değişmedi) | 100 | 100 | 97.0 | 93.3 | 26.6 |

Yani %96.5 eşiği düşük kaliteli okumaları (yaklaşık %3 ve üstü hata) belirgin biçimde
daha sık reddeder. Bunlar yanlış ada dönüşmez: hiçbir koşulda yanlış tür adı çıkmadı.

- Şüpheli kayıt QB044644.1 geri eklenince (71 kayıt) diğer sorguların sonucu değişmedi;
  yalnız kaydın kendisi adlandırılmadı.
- Süre (tek tam ITS, 70 referans, bu bilgisayar, iki koşu): NW ve SW yaklaşık 0.7–1.0 s,
  BLAST+ yaklaşık 50–80 ms; BLAST veritabanı kurulumu ayrıca yaklaşık 40–50 ms.

## 7. Raporda düzeltilmesi gereken eski ifadeler

| Konu | Yeni ifade |
| --- | --- |
| NW kısmi sorgular | Yalnız eşik sorunu değil: ilk aday %25'te 70 sorgunun 15'inde doğru, kısa referans (*P. ostreatus*) öne çıkıyor |
| Sabit ve nested sonuçlar | İki ayrı iz. "Sabit" = eski 95/80/1 taban politikası |
| %100 tam ITS doğruluğu | İç değerlendirme; 70 örnekte 32 farklı dizi var. Bağımsız testte tam ITS %97.5 (39/40) |
| Biopython kontrolü | Aktif kütüphanede yöntem başına 528 çift, hepsi eşit skor |
| Yöntem sıralaması | "En iyi algoritma" iddiası kurulmamalı |

## 8. Yöntem bölümüne eklenecekler

- Eşik seçimi ve test ayrımı: protokol testten önce yazıldı; sapmalar A1 ve A2 olarak
  kayıtlı; test bir kez çalıştırıldı ve sonrasında eşik değişmedi.
- Dış kayıtlar: `data/external/manifest.csv` (accession, voucher, yayın, SHA-256).
  ITS sınırı 92 kayıtta rRNA motifleriyle, 3 kayıtta anotasyonla belirlendi; kütüphane
  sınırlarından birkaç baz farklı olabilir.
- Kayıtların tür etiketleri GenBank'e gönderenin beyanıdır; bağımsız teşhis yoktur.
- Test kayıtları bağımsız koleksiyon garantisi taşımaz (aynı çalışmadan birden çok
  kayıt olabilir).
- AI kullanım beyanı: bu turda kod, deney ve denetimde Claude; protokol ve sonuç
  doğrulamasında Codex; literatür taramasında AGY kullanıldı. Dersin istediği biçimde
  yazılmalı.

## 9. Literatür (sayfalardan doğrulandı)

- Vu ve ark. 2019, *Studies in Mycology* 92:135–154. İpliksi mantarlarda ITS için
  öngörülen tür eşiği %99.6; türlerin %17'si ITS ile ayrılamıyor.
  https://pmc.ncbi.nlm.nih.gov/articles/PMC6020082/
- Nilsson ve ark. 2008. Tür içi ITS değişkenliği Basidiomycota'da ortalama %3.33;
  tek bir eşik uygun değil; 5.8S tür içinde çok korunmuş.
  https://pmc.ncbi.nlm.nih.gov/articles/PMC2614188/
- Raja ve ark. 2017. BLAST için başlangıç noktası ≥%80 coverage, ≥%97–100 benzerlik.
  https://pmc.ncbi.nlm.nih.gov/articles/PMC5368684/

Bu kaynaklar farklı mantar grupları üzerindedir; bizim eşiklerimizi doğrulamaz.
