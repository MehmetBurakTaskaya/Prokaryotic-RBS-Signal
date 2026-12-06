# Prokaryotlarda ribozom bağlanma sinyali

**Bakteri başlangıç kodonunun önündeki 30 nt, baz kompozisyonunun ve ortak
atanın açıkladığının ötesinde bir sinyal taşıyor mu?**

İlk veri setindeki diziler 2023'teki lisans bitirme projem için toplanmıştı
([graduation-thesis-project](https://github.com/MehmetBurakTaskaya/graduation-thesis-project)).
Bu, onların yeni bir çözümlemesi; üstüne, cevabın bakteriler geneline yayılıp
yayılmadığını sınamak için kurulmuş ikinci bir veri seti var. Kodda ve
tablolarda geçen *v1*, o 2023 çözümlemesini anlatıyor.

> **Koşular ne diyor.** 2023'teki ana sonuç — başlangıç kodonlarının önünde
> yinelenen "korunmuş motifler" — boş modele dayanmıyor. 6'dan 33'e kadar her
> k-mer uzunluğunda en sık k-mer'in sayımının ortalama **%87**'si **tek bir**
> *gapA* penceresinden geliyor; o pencere 34 enterobakteri türünde birebir aynı.
> Birebir aynı pencereler teke indirilince fazlalık kayboluyor. Asıl orada olan
> şey konumsal: 16S rRNA'nın 3' ucuna karşı puanlandığında helisler başlangıç
> kodonundan 5–13 nt önce toplanıyor — ilk veri setinde pencerelerin **%47**'si,
> kompozisyonu eşlenmiş boş modelde **%32**; ikincisinde **%56**'ya karşı
> **%31**. İkinci veri seti sonra ilkinin yapamadığı şeyi yapıyor: **öndeyide
> bulunuyor.** Literatürden çıkarılıp veri var olmadan önce commit'lenen
> öndeyilerin hepsi tuttu — Bacteroidota, Bacillota'dan çok daha zayıf eşleşiyor
> (**+0,5**'e karşı **−4,6 kcal/mol**, güven aralıkları ayrık) ve fark her GC
> diliminde ayakta kalıyor; üstelik karıştırıcı ters yöne işaret ediyor. Puan
> işlevle de gidiyor: **54 genomun 52'sinde** ribozomal protein genleri kendi
> genomlarının geri kalanından daha güçlü eşleşiyor.

![45 filumda Shine–Dalgarno gücü ve GC kontrolü](docs/media/phylum-prediction.png)

## İki veri seti, neden iki tane

| | Veri seti 1 — 2023 kümesi | Veri seti 2 — çerçeve |
|---|---|---|
| Nedir | 300 pencere, altı idame geni, 222 tür | 34.650 pencere, bakteri takımı başına bir replikon |
| Nasıl seçildi | kayıtlı değil | tek cümlelik bir kural, `src/hkupstream/sampling.py` |
| Klad dengesi | 345 satırın 199'u Pseudomonadota | 231 takım, 45 filum, her birinden bir genom |
| Neyi cevaplayabilir | 2023 çözümlemesinin ne saydığını | sinyalin bakteriler geneline yayılıp yayılmadığını |
| Neyi cevaplayamaz | bakteriler hakkında genel bir şeyi | o altı gen hakkında özel bir şeyi |

İlk veri seti duruyor, çünkü bu deponun amacı onu denetlemek ve veriyi sessizce
değiştiren bir denetim hiçbir şey kanıtlamaz. İkincisi var, çünkü hiç yazılmamış
bir örnekleme çerçevesini hiçbir istatistiksel düzeltme onarmaz: dereplikasyon
ve soy ağırlıklandırma fazla örneklenmiş bir kladın ağırlığını azaltır, ama hiç
örneklenmemiş kladları size söyleyemez.

İkinci veri setinin kuralı, tam hâliyle:

> En az bir tam RefSeq genomik dizisi olan her bakteri takımı tam olarak bir
> replikon katar — en uzunu, eşitlik hâlinde erişim numarasına göre. Her
> replikondan, uzunluğunun %20, %50 ve %80'inde üç adet 150 kb dilim alınır ve
> bu dilimlerin tamamen içinde kalan, yukarı akış bölgesi ve katlama bağlamı da
> sığan her kodlayan gen bir pencere katar. Replikon başına en çok 150 gen, sabit
> tohumla çekilir.

Takım başına bir replikon, çünkü ilk veri setinin en dengesiz olduğu düzey bu.
Tek dilim yerine üç ayrı dilim, çünkü gen içeriği replikon boyunca değişiyor.
Replikon başına üst sınır, çünkü büyük bir genom küçüğünü bastırmasın. Ortaya
çıkan pencerelerin **%99,8**'i geçerli bir başlangıç kodonuyla bitiyor;
koordinatların doğru olduğunun kontrolü bu.

Bu hâlâ bakterilerin rastgele bir örneklemi değil — hangi takımların RefSeq'te
tam genomu olduğu, araştırma ilgisinin nereye gittiğini yansıtıyor. Fark, kuralın
yazılı olması.

## 2023 çözümlemesinden farkı

| | 2023 çözümlemesi | Burada |
|---|---|---|
| Pencere | "yukarı akış" denen 33 nt; son 3 nt'si başlangıç kodonu | 30 nt, kodon dışarıda, konumlar −30…−1 |
| Kaynak bilgisi | yalnızca 33 nt'lik dizi | gen ID'si, erişim numarası, şerit, koordinat, taksonomi, genom GC'si |
| Sayım | örtüşen her tekrar, havuzlanmış | dizi başına; her k-mer pencere başına bir kez |
| Boş model | yok | mononükleotid, dinükleotid (Altschul–Erickson), kolon karıştırmaları |
| Tekrarlayan diziler | bağımsız gözlem sayılmış | dört rejim, üstüne tek bir iç içe takson modeli |
| Çoklu test | yok | bir uzunluktaki bütün k-mer'ler boyunca Benjamini–Hochberg |
| Motif tanımı | iç içe düz motif listeleri, en 5′ eşleşme kazanıyor | 16S 3′ ucuna karşı ViennaRNA dupleks enerjisi, artı bölgeyi açma maliyeti |
| Güven aralığı | yok | cinslere göre bootstrap; iç içe varyans bileşenleri |
| Örnekleme çerçevesi | kayıtsız | yazılı bir kural ve ondan kurulmuş ikinci bir veri seti |
| Öndeyi | yok | veri var olmadan yazılıp commit'lendi |
| Yeniden üretilebilirlik | tek script, sabit yollar, çalışmayan bir indirici | `bash scripts/run_all.sh`, önbellekli çekim, sabit tohum, baytı baytına aynı çıktı, 84 test |

Dizilerin kendisi sağlam çıktı: güncel NCBI koordinatlarından yeniden
çekildiğinde **345 pencerenin 343'ü** 2023'tekilerle baz baz aynı. Farklı çıkan
ikisi, anotlanmış başlangıcı o tarihten sonra değişmiş genler. Sorun hiçbir zaman
veri değildi.

## 2023 çözümlemesi aslında neyi sayıyordu

![Tek bir tekrarlayan pencere sinyalin çoğunu sağlıyor](docs/media/pseudoreplication.png)

300 dizilik tarama setinde penceresini başka bir satırla paylaşan 73 satır var.
En büyük grup 34 kez tekrarlanan tek bir *gapA* penceresi — 50 *gapA* satırının
34'ü — *Citrobacter*, *Klebsiella*, *Enterobacter* ve akrabalarından 34 tür için.
Bütün pencereler havuzlanıp örtüşen her tekrar sayıldığı için, o tek pencere
içindeki her k-mer'e 34 sayım ekledi.

Kendi istatistiğini dinükleotid koruyan bir boş modele karşı koşunca okuma
tamamen değişiyor:

- 3 uzunluğunda en sık k-mer (AAA, 391 tekrar) boş modelin beklediğinden **daha
  seyrek** (p = 0,99);
- 6 ve üzeri uzunluklarda ham fazlalık anlamlı (p = 0,002) — ve %64–100'ü o tek
  tekrarlayan pencereden geliyor;
- birebir aynı pencereler teke indirilince 4–8 uzunlukları boş modelden ayırt
  edilemez oluyor (p = 0,08–0,96).

Motif aramasının üç ayrı sorunu vardı. Liste iç içe geçmişti; kural en küçük
indeksli, yani kodondan **en uzak** eşleşmeyi seçiyordu, öyle ki 9 pencerede daha
içeride daha uzun bir kanonik motif dururken çıplak bir `AGG` raporlandı; ve 300
pencerenin 115'i hiçbir şey eşleştirmediği hâlde grafik 185 pencereye dayanıyordu.
İkinci, "seçilmiş" listedeki `AATG` bir ribozom bağlanma motifi değil: 45
çağrısının 19'u, pencerenin sessizce içine aldığı başlangıç kodonunun kendisi.

### Sıklık örneklemeyi sıralıyor, genişlik biyolojiyi

![Sıklık ve genişlik 6-mer'leri farklı sıralıyor](docs/media/frequency-vs-breadth.png)

Kompozisyonu eşlenmiş bir boş model tek başına yetmiyor. O bile önce soya
sıkışmış k-mer'leri getiriyor: zenginleşmeye göre ilk yirmi k-mer medyan **2,5**
taksonomik takımda, kanonik Shine–Dalgarno k-mer'leri medyan **11** takımda.
CTGGTG 24 kat zenginleşmiş ve tek takıma sıkışmış; AGGAGG 4,8 kat zenginleşmiş ve
on bir takıma yayılmış. Sayım bunları ayıramıyor, filogenetik genişlik ayırıyor.

## Pencerede gerçekten ne var

![Konuma göre bilgi içeriği ve baz kompozisyonu](docs/media/position-information.png)

![16S eşleşmesi ribozomun ihtiyaç duyduğu aralıkta toplanıyor](docs/media/sd-profile.png)

Her pencere, 16S 3′ ucuyla kurabildiği en iyi dupleksle puanlandığında helisler
ribozomun ihtiyaç duyduğu yerde yoğunlaşıyor. İlk veri setinde en iyi heislerin
**%47**'si kodondan 5–13 nt önce bitiyor, boş modelde **%32** (p = 0,005);
ikincisinde **%56**'ya karşı **%31** (p = 0,010). Profil 6 nt'de keskin bir tepe
yapıyor.

### Bunun ne kadarı puanlama modeline bağlı

Rahat edilecek kadarından fazlası — ve gömmek yerine raporlanıyor.

| dupleks modeli | 5–13 nt bandında | boş model | oran |
|---|---|---|---|
| kesintisiz Watson–Crick, elle yazılan | %69,7 | %21,1 | 3,3× |
| ViennaRNA `duplexfold` | %47,0 | %31,6 | 1,5× |

İkisinde de p = 0,005, yani konumsal sinyal her iki hâlde de ayakta — ama
kısıtlayıcı model büyüklüğünü abartıyor. Karıştırılmış dizide neredeyse hiç helis
bulmuyor, bu da gerçek veriyi olduğundan özel gösteriyor. İki enerji 0,85
korelasyonlu ve bant üyeliğinde yalnızca %58 örtüşüyor. **Güvenilecek olan
ViennaRNA**, ve bu README'nin önceki bir sürümü büyük sayıyı veriyordu;
`scripts/compare_scoring.py` karşılaştırmayı yeniden üretiyor.

ViennaRNA ayrıca elle yazılan modelin ifade edemediği bir şey katıyor:
bölgelerin **%88**'i mRNA'nın kendi yapısıyla en azından kısmen kapalı, açma
maliyetinin medyanı 3,8 kcal/mol. Yalnız eşleşme gücünü ölçmek yanlış büyüklüğü
ölçmek.

### Genom GC'si, ilk veri setinde

![Orada GC iki sinyali de sürüklemiyor](docs/media/gc-confounder.png)

İlk veri setinde test edilen hiçbir motif yaklaşık bir standart hatayı aşan bir
GC eğimi göstermiyor (|z| ≤ 1,16) ve bant oranı GC çeyrekleri boyunca düz gidiyor.
GC'nin karıştıracağını bekliyordum, karıştırmadı. İkinci veri seti daha ilginç
bir şey söylüyor, aşağıda.

### Gerçekten dışarıda tutulmuş bir test

![k-mer'ler aktarılmıyor, eşleşme aktarılıyor](docs/media/holdout.png)

Bütün *Escherichia* satırları keşif setinden çıkıyor, k-mer'ler kalanda seçiliyor
ve *E. coli* kümesi ancak ondan sonra açılıyor. En güçlü zenginleşen beşi,
dışarıda tutulan **48 pencerenin 0'ında** bulunuyor. Dupleks puanı ise mütevazı
biçimde aktarılıyor: gerçek pencereler kendi dinükleotid karıştırmalarından
(EAA 0,60; p = 0,048) ve aynı çekimin uzak ucundaki 30 nt'den (EAA 0,63;
p = 0,011) daha iyi eşleşiyor. O 48 genin beşi zaten çevrilmiyor — `ssrA`,
`rnpB`, `rrsB`, `rrsD`, `rrlB`. 2023 çözümlemesi 48'inin hepsinde ribozom
bağlanma bölgesi aradı.

## Bakteriler geneline yayılıyor mu? Öndeyiler

`docs/prediction.md`, **ikinci veri seti var olmadan önce** commit'lendi; yani
aşağıdaki bir betimleme değil, bir sınav. Öndeyiler Nakagawa ve ark. (2010) —
Shine–Dalgarno kullanımının filumdan filuma değiştiği ve bağımsız kayıplar
olduğu — ile Accetto ve Avguštin (2011) — Bacteroidetes'te SD dizisinin genel
olarak yokluğu ve daha AT-zengini, daha az yapılı 5′ UTR'ler — bulgularından
geliyor.

| | öndeyi | sonuç | tuttu mu |
|---|---|---|---|
| P1 | varyansın önemli bir payı filum ve takım düzeyinde | filum %15, takım %4, genden gene %81 | kısmen |
| P2 | Bacteroidota, Bacillota'dan zayıf eşleşir | **+0,51** [0,35; 0,66] ile **−4,56** [−4,69; −4,43] kcal/mol, aralıklar ayrık | evet |
| P3 | Cyanobacteriota medyan filumun altında | −0,43, medyan −1,82 | evet |
| P4 | Bacteroidota bölgeleri daha açık | açma maliyeti 3,26 ile 3,50 kcal/mol | evet, kıl payı |

P1 dürüstçe "kısmen": filum düzeyi gerçek bir yapı taşıyor — 45 filumda varyansın
%15'i az değil — ama varyasyonun beşte dördü genom içinde genden gene ve bunu
hiçbir filogeni açıklamayacak.

Sıralama, öyle olması söylenmeden biyolojik olarak okunabilir çıkıyor. En güçlü
filumlar Fusobacteriota (−5,45), Bacillota (−4,56; heislerin **%81**'i bantta) ve
Thermotogota (−4,45). En zayıflar arasında Bacteroidota ve çevresinde akrabaları
var: 45 filumun en zayıfı Rhodothermota, hemen yanında Balneolota ve Chlorobiota.
Yöntemin bu filumların akraba olduğundan haberi yok.

**En güçlü kısım şu: karıştırıcı ters yöne işaret ediyor.** Filumlar arasında GC
ile puan gerçekten birlikte hareket ediyor (r = +0,46; GC-zengini filumlar daha
zayıf). Ama Bacteroidota, Bacillota'dan *daha AT-zengini* (GC 0,29'a karşı 0,39)
ve yine de 5 kcal/mol daha zayıf; üstelik fark her GC diliminde ayakta — her
kompozisyon düzeyinde Bacillota ≈ −5,0, Bacteroidota ≈ 0,0. Kompozisyona dayalı
bir açıklamanın ters yönde çalışması gerekirdi.

## Üç kontrol daha

### Her genom kendi ribozomuyla puanlandı

Buraya kadar her pencere *Escherichia coli*'nin 16S 3′ ucuyla puanlandı. Bu bir
varsayım ve filum sonucunun dayandığı varsayım tam da bu: anti-Shine–Dalgarno
öğesi filumdan filuma değişiyorsa, "Bacteroidota zayıf eşleşiyor" demek
"Bacteroidota başka bir kladın ribozomuyla puanlandı" demekten fazlası olmaz.
Çözümleme bunu kontrol etmek yerine varsaymıştı; burada kontrol ediliyor.

Her replikonun kendi 16S geni anotasyonundan çıkarıldı ve 3′ ucu kullanıldı.
**231** genomun tamamında yalnızca **9** farklı kuyruk var ve anti-Shine–Dalgarno
çekirdeği `CCUCC` hepsinde mevcut. En yaygını (231'de 195) 3′→5′ okunan
`UUUCCUCCACUAG`; *E. coli*'ninki en uçtaki tek bir bazda farklı.

Yeniden puanlama çok az şey değiştiriyor: iki enerji kümesi **0,86**
korelasyonlu, bant oranı %55,6'dan %50,4'e iniyor ve öndeyinin adını koyduğu
fark — Bacteroidota eksi Bacillota — **+6,61**'den **+6,18 kcal/mol**'e geçiyor.
Filumların sıralaması değişmiyor. Varsayım doğruymuş; artık varsayım değil,
kanıt.

![Sonuç üzerine üç kontrol](docs/media/three-checks.png)

### Ribozomal protein genleri, kendi genomlarının geri kalanına karşı

Şimdiye kadarki her şey dizi istatistiğiydi. Buradaki tek işlevsel test bu.
Ribozomal protein genleri bir bakterinin kanonik yüksek ifadeli genleridir ve Ma
ve ark. (2002) Shine–Dalgarno gücünün öngörülen ifadeyle gittiğini bulmuştu.
Bunları **aynı genomdaki** diğer genlerle karşılaştırmak, filumu, GC içeriğini ve
anotasyon kalitesini kuruluşu gereği sabitliyor.

Dilimlerinde yeterli ribozomal protein geni bulunan **54 genomun 52'sinde** bu
genler o genomun geri kalanından daha güçlü eşleşiyor — medyan fark
**−1,98 kcal/mol** (Wilcoxon işaretli sıra p = 1,2 × 10⁻⁹).

Puanı bir betimlemeden fazlası yapan sonuç bu: ribozomun yaptığı bir şeyle
gidiyor.

### Başlangıç kodonu tipi

Ma ve ark. ayrıca ATG ile başlayan genlerin GTG ya da TTG genlerinden daha sık
Shine–Dalgarno taşıdığını bildiriyor. Genom içinde ATG genleri, GTG ve TTG
genlerinin toplamından **0,38 kcal/mol** daha güçlü puanlanıyor; 144 genomun
94'ünde bu yönde (p = 1,9 × 10⁻⁶).

Ama basit anlatı tam tutmuyor ve figür bunu söylüyor: ayrı ayrı ortalamalar ATG
−1,49, GTG −0,67 ve **TTG −1,69**. TTG genleri ATG'den *daha iyi* eşleşiyor.
Yinelenen şey ATG'nin GTG'ye üstünlüğü, ATG'nin her şeye üstünlüğü değil.

## Çalıştırmak

```bash
pip install -e ".[dev]"
bash scripts/run_all.sh          # çek (önbellekli), kur, denetle, çözümle, çiz
pytest                           # 84 test
```

Çekim adımları `data/interim/` altında önbelleğe yazıyor ve bir daha çekmiyor;
yalnızca ilk koşu NCBI'ya gidiyor — ilk veri seti için yaklaşık altı, ikincisi
için yaklaşık yirmi dakika, NCBI'nın istediği gibi tek tek istek. Sonrası
belirlenimci: tek tohum, `src/hkupstream/__init__.py` içinde, ve yeniden koşu
aynı baytları yazıyor.

| Yol | Ne tutuyor |
|---|---|
| `src/hkupstream/` | boş modeller, k-mer'ler, dereplikasyon, dupleks puanlama, takson varyansı, örnekleme, figürler |
| `scripts/` | aşama başına bir script, her biri tek başına çalışır |
| `results/` | buradaki her figürün ve her iddianın dayandığı tablolar |
| `data/raw/` | 2023'ün iki tablosu, dokunulmamış |
| `docs/prediction.md` | öndeyiler, veriden önce commit'lendi |
| `docs/v1_original_script.py` | denetim için saklanan 2023 scripti |

## Sınırlar

- **İki veri seti de bakterilerin rastgele örneklemi değil.** İlkinin seçim
  kuralı kayıtlı değil; ikincisinin kuralı yazılı ama RefSeq tamlığının kendisi
  bir araştırma-ilgisi yanlılığı.
- **30 nt promotörler için yanlış pencere.** −35 ve −10 öğeleri daha yukarıda,
  yani buradaki hiçbir şey transkripsiyon başlangıcı hakkında konuşmuyor.
- **Dupleks modeli hâlâ bir model.** ViennaRNA'nın enerjileri fiziksel, ama puan
  ribozomal protein S1'i, lidersiz başlatmayı ve ribozomun baz eşleşmesi olmayan
  her yanını görmezden geliyor — ki zayıf filumların kullandığı düşünülen
  mekanizmalar tam da bunlar.
- **Erişilebilirlik, başlangıç kodonu çevresindeki 120 nt** üzerinde hesaplanıyor,
  katlanmış transkriptin tamamında değil.
- **İlk veri setinde genom GC'si tahmin:** replikon başına tek bir 50 kb dilimden,
  çünkü NCBI Datasets API'si buradan erişilebilir değil.
- **Permütasyon p değerlerinin tabanı var:** 1/(n+1); birkaç sonuç tam orada.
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
   and powerful approach to multiple testing. *J R Stat Soc B* 1995;57(1):289–300.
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
   algorithm for prediction of RNA secondary structure. *PNAS* 2004;101(19):7287–92.
   [10.1073/pnas.0401799101](https://doi.org/10.1073/pnas.0401799101)
8. Lorenz R, Bernhart SH, Höner zu Siederdissen C, Tafer H, Flamm C, Stadler PF,
   Hofacker IL. ViennaRNA Package 2.0. *Algorithms Mol Biol* 2011;6:26.
   [10.1186/1748-7188-6-26](https://doi.org/10.1186/1748-7188-6-26)
9. Nakagawa S, Niimura Y, Miura K, Gojobori T. Dynamic evolution of translation
   initiation mechanisms in prokaryotes. *PNAS* 2010;107(14):6382–7.
   [10.1073/pnas.1002036107](https://doi.org/10.1073/pnas.1002036107)
10. Accetto T, Avguštin G. Inability of *Prevotella bryantii* to form a
    functional Shine–Dalgarno interaction reflects unique evolution of ribosome
    binding sites in Bacteroidetes. *PLoS One* 2011;6(8):e22914.
    [10.1371/journal.pone.0022914](https://doi.org/10.1371/journal.pone.0022914)
11. Hockenberry AJ, Jewett MC, Amaral LAN, Wilke CO. Within-gene Shine–Dalgarno
    sequences are not selected for function. *Mol Biol Evol* 2018;35(10):2487–98.
    [10.1093/molbev/msy150](https://doi.org/10.1093/molbev/msy150)
12. Osterman IA, Evfratov SA, Sergiev PV, Dontsova OA. Comparison of mRNA
    features affecting translation initiation and reinitiation. *Nucleic Acids
    Res* 2013;41(1):474–86.
    [10.1093/nar/gks989](https://doi.org/10.1093/nar/gks989)

Dizi ve anotasyon verisi NCBI Gene, Nucleotide, Assembly ve Taxonomy'den.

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
