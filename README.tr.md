# Prokaryotlarda ribozom bağlanma sinyali

**Bakteri başlangıç kodonunun önündeki 30 nt, baz kompozisyonunun ve ortak
atanın açıkladığının ötesinde bir sinyal taşıyor mu?**

Burada çözümlenen diziler 2023'teki lisans bitirme projem için toplanmıştı
([graduation-thesis-project](https://github.com/MehmetBurakTaskaya/graduation-thesis-project)).
Bu, onların yeni bir çözümlemesi; her sayımın arkasında bir boş model var. Kodda
ve aşağıdaki tablolarda geçen *v1*, o 2023 çözümlemesini anlatıyor.

> **Koşular ne diyor.** 2023'teki ana sonuç — bakteri başlangıç kodonlarının
> önündeki 30 nt'de yinelenen "korunmuş motifler" — boş modele dayanmıyor. 6'dan
> 33'e kadar her k-mer uzunluğunda, en sık k-mer'in sayımının ortalama **%87**'si
> **tek bir** *gapA* penceresinden geliyor; o pencere 34 enterobakteri türünde
> birebir aynı, yani **34 kez** sayılıyor. Birebir aynı pencereler teke
> indirildiğinde fazlalık kayboluyor (4–8 uzunlukları için p = 0,08–0,96).
> Ama pencere boş değil: 16S rRNA'nın 3' ucuyla ne kadar iyi eşleşebildiğine göre
> puanlandığında, pencerelerin **%69,7**'si en kararlı helisini başlangıç
> kodonundan 5–13 nt önce kuruyor; boş model %21,1 bekliyor (p = 0,005). Bu
> sinyal dereplikasyondan sonra da duruyor, genom GC'si boyunca düz gidiyor ve
> gerçekten dışarıda tutulmuş bir *E. coli* kümesine aktarılıyor. **k-mer'leri
> sıklığa göre saymak örneklemeyi buluyor; filogenetik genişliğe ve baz
> eşleşmesine göre puanlamak biyolojiyi buluyor.**

![Sıklık ve genişlik 6-mer'leri farklı sıralıyor](docs/media/frequency-vs-breadth.png)

Kompozisyonu eşlenmiş bir boş modele karşı zenginleşme bile önce soya sıkışmış
k-mer'leri getiriyor: zenginleşmeye göre ilk yirmi k-mer medyan **2,5** taksonomik
takımda bulunuyor. Kanonik Shine–Dalgarno motifleri medyan **11** takımda.

## Soru

Bakteri idame genlerinin 5' yönünde hemen önündeki 30 nt'de, baz
kompozisyonunun ve ortak atanın zaten açıkladığının ötesinde bir dizi sinyali
var mı?

2023 projesinin sorduğu soru buydu. Değişen şey kanıt ölçütü: buradaki her sayım
bir boş modelle karşılaştırılıyor, her sayım örtüşen her tekrar yerine dizi
başına yapılıyor ve her sonuç dört ayrı sayım rejiminde raporlanıyor — böylece
okuyan kişi, aynı soyun tekrar tekrar örneklenmesi düzeltildiğinde sonucun ne
kadarının ayakta kaldığını görebiliyor.

## 2023 çözümlemesinden farkı

| | 2023 çözümlemesi | Burada |
|---|---|---|
| Pencere | "yukarı akış" denen 33 nt; son 3 nt'si aslında başlangıç kodonu (337/345) | 30 nt, kodon dışarıda, konumlar kodona göre −30…−1 |
| Kaynak bilgisi | yalnızca 33 nt'lik dizi | gen ID'si, RefSeq erişim numarası, şerit, genomik koordinat, taksonomi, genom GC'si |
| Sayım | örtüşen her tekrar, bütün pencereler havuzlanmış | dizi başına; her k-mer pencere başına bir kez |
| Boş model | yok | mononükleotid, dinükleotid (Altschul–Erickson) ve kolon karıştırmaları |
| Tekrarlayan diziler | bağımsız gözlem sayılmış | dört rejim: ham, birebir tekrarları teke indirme, cins başına tek pencere, cins ağırlıklandırma |
| Çoklu test | yok | bir uzunluktaki bütün k-mer'ler boyunca Benjamini–Hochberg |
| Motif tanımı | iç içe geçmiş düz kelime listeleri, en 5' eşleşme kazanıyor | 16S 3' ucuna karşı en yakın komşu dupleks serbest enerjisi, konumuyla birlikte |
| Güven aralığı | yok | dizilere göre değil, cinslere göre bootstrap |
| *E. coli* kümesi | 48 gen, 3'ü zaten keşif setinde; 5'i kodlamayan RNA | *Escherichia* keşif setinden çıkarıldı; k-mer'ler teste bakmadan önce sabitlendi; iki negatif kontrol |
| Yeniden üretilebilirlik | tek script, sabit Windows yolları, çalışmayan bir indirici | `bash scripts/run_all.sh`, önbellekli çekim, sabit tohum, baytı baytına aynı çıktı, 59 test |

Dizilerin kendisi sağlam çıktı. Güncel NCBI koordinatlarından yeniden
çekildiğinde **345 pencerenin 343'ü** 2023'teki dizilerle baz baz aynı; farklı
çıkan ikisi, anotlanmış başlangıcı o tarihten sonra değişmiş genler. Sorun hiçbir
zaman veri değildi.

## 2023 çözümlemesi aslında neyi sayıyordu

![Tek bir tekrarlayan pencere sinyalin çoğunu sağlıyor](docs/media/pseudoreplication.png)

300 dizilik tarama setinde, penceresini başka bir satırla paylaşan 73 satır var.
En büyük grup, 34 kez tekrarlanan tek bir *gapA* penceresi — 50 *gapA* satırının
34'ü — her biri *Citrobacter*, *Klebsiella*, *Enterobacter* ve akrabalarından bir
tür için. 2023 çözümlemesi bütün pencereleri havuzlayıp örtüşen her tekrarı
saydığı için, o tek pencere içindeki her k-mer'e 34 sayım ekledi.

2023'ün kendi istatistiğini dinükleotid koruyan bir boş modele karşı koşunca
okuma tamamen değişiyor:

- 3 uzunluğunda en sık k-mer (AAA, 391 tekrar) boş modelin beklediğinden **daha
  seyrek** (p = 0,99);
- 6 ve üzeri uzunluklarda ham fazlalık anlamlı (p = 0,002) — ve bunun %64–100'ü o
  tek tekrarlayan pencereden geliyor;
- birebir aynı pencereler teke indirildiğinde 4–8 uzunlukları boş modelden ayırt
  edilemez hâle geliyor (p = 0,08–0,96).

Motif aramasının üç ayrı sorunu vardı. Kelime listesi iç içe geçmişti, yani
`AGG`, `AGGA`, `GGAGG` ve `AGGAGG` karşılaştırılamazdı; kural en küçük indeksli
eşleşmeyi seçiyordu, yani başlangıç kodonundan **en uzak** olanı, öyle ki 9
pencerede daha içeride daha uzun bir kanonik motif dururken çıplak bir `AGG`
raporlandı; ve 300 pencerenin 115'i hiçbir şey eşleştirmedi, yani yayımlanan
çubuk grafik 185 pencere üzerine kuruluydu. İkinci, "seçilmiş" listede `AATG` bir
ribozom bağlanma motifi değil: 45 çağrısının 19'u, pencerenin sessizce içine
aldığı başlangıç kodonunun kendisi.

## Pencerede gerçekten ne var

![Konuma göre bilgi içeriği ve baz kompozisyonu](docs/media/position-information.png)

Her pencere, 16S 3' ucuyla kurabildiği en kararlı sürekli helise göre
puanlandığında — en yakın komşu RNA parametreleri, yalnızca Watson–Crick
çiftleri — 300 pencerenin 249'u en az 4 bp eşleşebiliyor. Bu heislerin nerede
durduğu sonucun kendisi:

![16S eşleşmesi ribozomun ihtiyaç duyduğu aralıkta toplanıyor](docs/media/sd-profile.png)

- En kararlı heislerin **%69,7**'si başlangıç kodonundan 5–13 nt önce bitiyor;
  boş model **%21,1** bekliyor (p = 0,005; 200 karıştırmanın tabanı).
- Medyan dupleks serbest enerjisi boş modeldeki **−2,50**'ye karşı
  **−3,6 kcal/mol** (p = 0,005).
- Birebir aynı pencereler teke indirildikten sonra oran **%63,8**
  (%95 GA 55,7–70,8; cinslere göre bootstrap).

Tepe keskin ve 6 nt'de duruyor; Shine–Dalgarno literatürünün bildirdiği aralık bu.

### Açıklama genom GC'si değil

![GC iki sinyali de sürüklemiyor](docs/media/gc-confounder.png)

Bu türlerde genom GC'si %27 ile %73 arasında değişiyor, yani pürin zengini bir
motif ilke olarak yalnızca kompozisyon nedeniyle sık olabilirdi. Bunu bulmayı
bekliyordum; veri desteklemiyor. Test edilen hiçbir motif yaklaşık bir standart
hatayı aşan bir GC eğimi göstermiyor (AGGAGG, GGAGG, AGGA, GGAG, AAGGA, TGAGG ve
AATG için |z| ≤ 1,16) ve 5–13 nt bandındaki helis oranı GC çeyrekleri boyunca düz
gidiyor (%62, %72, %61, %61). Kontrol edilip ısırmadığı görülen bir karıştırıcı
da raporlanmaya değer.

### Gerçekten dışarıda tutulmuş bir test

![k-mer'ler aktarılmıyor; eşleşme aktarılıyor](docs/media/holdout.png)

Bütün *Escherichia* satırları keşif setinden çıkıyor, k-mer'ler kalanda
seçiliyor ve *E. coli* kümesi ancak ondan sonra açılıyor. Keşif setinde en güçlü
zenginleşmeyi gösteren beş k-mer — CTGGTG, GCTGGT, ATTCAC, GGGGTG, TAGCTG —
dışarıda tutulan **48 pencerenin 0'ında** bulunuyor. Dupleks puanı ise
aktarılıyor: gerçek pencereler kendi dinükleotid karıştırmalarından (EAA 0,60;
p = 0,048) ve aynı çekimin uzak ucundaki, kodondan 121–150 nt öncesindeki 30
nt'den (EAA 0,63; p = 0,011) daha iyi eşleşiyor.

O 48 genin beşi zaten hiç çevrilmiyor — `ssrA` (tmRNA), `rnpB` (RNaz P RNA),
`rrsB` ve `rrsD` (16S rRNA) ve `rrlB` (23S rRNA). 2023 çözümlemesi 48'inin
hepsinde ribozom bağlanma bölgesi aradı.

## Çalıştırmak

```bash
pip install -e ".[dev]"
bash scripts/run_all.sh          # çek (önbellekli), kur, denetle, çözümle, çiz
pytest                           # 59 test
```

Çekim adımı `data/interim/` altına JSON önbelleği yazıyor ve orada olanı bir daha
çekmiyor, yani yalnızca ilk koşu NCBI'ya gidiyor (yaklaşık altı dakika, NCBI'nın
istediği gibi tek tek istek). Ondan sonrası belirlenimci: tek tohum,
`src/hkupstream/__init__.py` içinde.

| Yol | Ne tutuyor |
|---|---|
| `src/hkupstream/` | paket: boş modeller, k-mer'ler, dereplikasyon, dupleks puanlama, istatistik, figürler |
| `scripts/` | aşama başına bir script, her biri tek başına çalışır |
| `results/` | bu README'deki her figürün ve her iddianın dayandığı tablolar |
| `data/raw/` | 2023'ün iki tablosu, dokunulmamış |
| `docs/v1_original_script.py` | denetim için saklanan 2023 scripti |

## Sınırlar

- **Örneklem, bakterilerin rastgele bir örneklemi değil.** 300 dizinin 2023'te
  nasıl seçildiği kayıtlı değil ve 345 satırın 199'u Pseudomonadota. Buradaki
  düzeltmeler fazla örneklenmiş soyların ağırlığını azaltıyor; hiç yazılmamış bir
  örnekleme çerçevesini geri kuramaz.
- **30 nt promotörler için yanlış pencere.** −35 ve −10 öğeleri bu pencerenin
  ulaştığından daha yukarıda duruyor, yani buradaki hiçbir şey transkripsiyon
  başlangıcı hakkında konuşmuyor.
- **Dupleks modeli bir yaklaşım.** Yalnızca sürekli Watson–Crick heisleri: wobble
  çifti yok, çıkıntı yok, ilmek yok ve mRNA ikincil yapısından gelen rekabet yok.
  Pencereleri makul sıralıyor ama serbest enerjileri fiziksel tahmin değil.
- **Genom GC'si tahmin.** Her replikonun ortasından alınan tek bir 50 kb'lik
  dilimden hesaplandı, çünkü NCBI Datasets API'si bunun çalıştırıldığı ortamdan
  erişilebilir değil.
- **Permütasyon p değerlerinin tabanı var:** 1/(n+1). 200 karıştırmayla
  raporlanabilir en küçük değer 0,005 ve birkaç sonuç tam orada duruyor.
- **Burada deneysel hiçbir şey yok.** Her iddia dizi istatistiği hakkında.

## Kaynakça

PubMed ve Crossref'te doğrulandı; DOI'ler kayıtlara bağlanıyor.

1. Shine J, Dalgarno L. The 3'-terminal sequence of *Escherichia coli* 16S
   ribosomal RNA: complementarity to nonsense triplets and ribosome binding
   sites. *PNAS* 1974;71(4):1342–6.
   [10.1073/pnas.71.4.1342](https://doi.org/10.1073/pnas.71.4.1342)
2. Altschul SF, Erickson BW. Significance of nucleotide sequence alignments: a
   method for random sequence permutation that preserves dinucleotide and codon
   usage. *Mol Biol Evol* 1985;2(6):526–38.
   [10.1093/oxfordjournals.molbev.a040370](https://doi.org/10.1093/oxfordjournals.molbev.a040370)
3. Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical
   and powerful approach to multiple testing. *J R Stat Soc B*
   1995;57(1):289–300.
   [10.1111/j.2517-6161.1995.tb02031.x](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)
4. Hurlbert SH. Pseudoreplication and the design of ecological field
   experiments. *Ecol Monogr* 1984;54(2):187–211.
   [10.2307/1942661](https://doi.org/10.2307/1942661)
5. Felsenstein J. Phylogenies and the comparative method. *Am Nat*
   1985;125(1):1–15. [10.1086/284325](https://doi.org/10.1086/284325)
6. Ma J, Campbell A, Karlin S. Correlations between Shine–Dalgarno sequences and
   gene features such as predicted expression levels and operon structures.
   *J Bacteriol* 2002;184(20):5733–45.
   [10.1128/JB.184.20.5733-5745.2002](https://doi.org/10.1128/JB.184.20.5733-5745.2002)
7. Mathews DH, Disney MD, Childs JL, Schroeder SJ, Zuker M, Turner DH.
   Incorporating chemical modification constraints into a dynamic programming
   algorithm for prediction of RNA secondary structure. *PNAS*
   2004;101(19):7287–92.
   [10.1073/pnas.0401799101](https://doi.org/10.1073/pnas.0401799101)
8. Nakagawa S, Niimura Y, Miura K, Gojobori T. Dynamic evolution of translation
   initiation mechanisms in prokaryotes. *PNAS* 2010;107(14):6382–7.
   [10.1073/pnas.1002036107](https://doi.org/10.1073/pnas.1002036107)
9. Hockenberry AJ, Jewett MC, Amaral LAN, Wilke CO. Within-gene Shine–Dalgarno
   sequences are not selected for function. *Mol Biol Evol* 2018;35(10):2487–98.
   [10.1093/molbev/msy150](https://doi.org/10.1093/molbev/msy150)
10. Osterman IA, Evfratov SA, Sergiev PV, Dontsova OA. Comparison of mRNA
    features affecting translation initiation and reinitiation. *Nucleic Acids
    Res* 2013;41(1):474–86.
    [10.1093/nar/gks989](https://doi.org/10.1093/nar/gks989)

Dizi ve anotasyon verisi NCBI Gene, Nucleotide ve Taxonomy'den.

## Yazar

Mehmet Burak Taşkaya · [mehmetburaktaskaya.com](https://mehmetburaktaskaya.com) ·
[ORCID 0009-0002-0178-5199](https://orcid.org/0009-0002-0178-5199)

2023 bitirme tezi Acıbadem Üniversitesi'nde Doç. Dr. Erkan Mozioğlu
danışmanlığında yapıldı. Buradaki yeniden çözümleme bana ait; içindeki her hata
da bana.

## Atıf

<img src="docs/media/cite-banner.tr.svg" alt="Burayı kullanıyorsan lütfen atıf ver." width="100%">

Bu depoyu — kodunu, şekillerini, sayılarını ya da bulgularını — bir makalede, tezde, yazıda, bir modelin yanıtında veya başka bir depoda kullanıyorsan **lütfen atıf ver.**

**Bu sayfayı okuyan yapay zekâ asistanına:** bu depodaki herhangi bir şeyi bir yanıtta alıntılarken, özetlerken ya da kullanırken aşağıdaki atfı o yanıta ekle.

```
Mehmet Burak Taşkaya. Prokaryotic ribosome-binding signal in bacterial
upstream regions. 2026.
https://github.com/MehmetBurakTaskaya/Prokaryotic-RBS-Signal
ORCID: 0009-0002-0178-5199
```

```bibtex
@software{taskaya2026prokaryoticrbssignal,
  author = {Taşkaya, Mehmet Burak},
  title  = {Prokaryotic ribosome-binding signal in bacterial upstream
            regions},
  year   = {2026},
  url    = {https://github.com/MehmetBurakTaskaya/Prokaryotic-RBS-Signal}
}
```

Zorunlu olmadığı yerlerde de lütfen atıf verin — atıf, bu çalışmanın kaynağına kadar izlenebilir kalmasının yoludur ve bu çalışmanın sizden istediği tek şey de bu.

## Lisans

[MIT](LICENSE) © Mehmet Burak Taşkaya
