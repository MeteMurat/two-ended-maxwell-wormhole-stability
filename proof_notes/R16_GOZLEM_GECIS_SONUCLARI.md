# Sabit R16: geçiş, gelgit ve ilk gözlemsel öngörüler

30 Ekim 2026 — R1

Bu çalışma, daha önce tam Windows tekrarıyla doğrulanmış küresel doğrusal enerji/orbital kararlılık sonucunun üzerine yeni geometrik hesaplar ekler. Eylem, arka plan ve a=10⁻⁸, Q=10⁻⁶⁰, b=2×10⁹ m parametreleri değiştirilmedi. Yeni hesaplar tam kararlılık teoremini yeniden çalıştırmaz.

## 1. Fiziksel varsayım ve metrik

Minimal bağlanan ışık ve kütlesi ihmal edilebilir nötr test cisimleri ele alındı:

\[ds^2=-N(x)^2c^2dt^2+dr^2+R(r)^2d\Omega^2,\quad x=b/R,\quad (dR/dr)^2=B(x).\]

\[B=(1-x)(1+x/2+d_2x^2),\qquad N=1-x/4+z_2x^2+z_3x^3.\]

Katsayılar değişmez özgün Python kaynağıyla kesin sembolik eşitlik ve SHA-256 üzerinden karşılaştırılır. N(1)=0.62760416671875…>0. İki uçta N→1; t bu ortak asimptotik saat normalizasyonunu kullanır.

## 2. Kesin radyal gelgit sonucu

Statik ortonormal eğrilik bileşenleri A=N″/N, C=N′R′/(NR), D=−R″/R olsun; bu paragraftaki türevler proper radyal r koordinatına aittir. Radyal jeodeziğin korunan özgül enerjisi E=Nγ olduğunda yolcu çerçevesinin gelgit özdeğerleri:

\[\lambda_\parallel=A,\qquad \lambda_\perp=\frac{E^2}{N^2}C+\left(\frac{E^2}{N^2}-1\right)D.\]

İki enine özdeğer eşittir. 2 m ayrım için operatör normundan alınan maksimum göreli ivme c²(2 m) max(|λ∥|,|λ⊥|) olarak hesaplandı. Erişilebilir bütün radyal N(x)≤E≤1 jeodeziklerinde:

\[\boxed{\Delta a\le0.06915019030755\ldots\ \mathrm{m\,s^{-2}}=0.0070513570187\ldots\,g.}\]

Maksimum E=1 ve boğazda, enine bileşende elde edilir. Bu örneklenmiş bir maksimum değildir: 15 kesin rasyonel Bernstein sertifikası tam [0,1] aralığında ilgili polinom eşitsizliklerini kanıtlar. Dört Riemann bileşeni koordinat Christoffel hesabıyla ayrıca doğrulandı. Sonuç radyal jeodeziklere aittir; açısal momentumu olan veya itkiyle yönetilen bütün yörüngelere aktarılmaz. Eski 0.269627 m/s² bütçesi korunmuş geometri için daha muhafazakâr bir kayıttı; bu yeni sonuç daha dar belirtilmiş radyal sınıfta keskin sınır verir.

## 3. İki açık geçiş senaryosu

Her senaryoda iki simetrik uçta aynı areal yarıçap R_s seçilir. Cisim ilk uçta anlık durgun bırakılır; E=N(b/R_s) ile boğazı geçip diğer uçta anlık durgun hale gelir. Bu olaylar jeodeziğin dönüş noktalarıdır; varışta tutulmazsa tekrar düşer. Geodezik boyunca öz-ivme sıfırdır.

| Nicelik | R_s=20b | R_s=1500b |
|---|---:|---:|
| Her uçtaki areal yarıçap | 4×10¹⁰ m | 3×10¹² m |
| Yolcu öz-zamanı | 43.957993 dakika | 19.929409 gün |
| Asimptotik koordinat zamanı | 45.627473 dakika | 19.939402 gün |
| Boğazda yerel hız | 0.77201349 c | 0.77844825 c |
| Maksimum 2 m gelgit ivmesi | 0.066295648 m/s² | 0.069112161 m/s² |
| Maksimum gelgit / g | 0.006760275 | 0.007047479 |
| Uçta sabit kalma öz-ivmesi | 2907.5535 g | 0.50923801 g |

Sabit kalma ivmesi a_hover=c²|N′|/N üzerinden hesaplandı. 20b senaryosu kısa bir matematiksel referanstır; uçta sabit bekleme ivmesi çok büyüktür. 1500b senaryosunda uçtaki statik destek ivmesi 1g altında, geçişte test cisminin öz-ivmesi sıfırdır. 1500b senaryosunun sabit-zaman kesitindeki iki uç arası proper mesafesi 6.0060993×10¹² m'dir. Verilen süreler 80/120 basamakta ve bağımsız areal-yarıçap değişken dönüşümüyle doğrulandı.

Bu hesaplar ideal test cismi ve tidal/ivme bütçesidir. Araç inşası, sonlu kütle geri tepkisi, radyasyon ve parçacık çarpışmaları, yaşam destek, yakıt ve varışta tutunma tasarımı hesaplanmadı. Bu nedenle kapsamlı insan güvenliği veya uygulanabilir mühendislik iddiası kurulmaz.

## 4. İlk nicel ışık öngörüleri

Işık etki parametresi p=Lc/E_γ alınır. Optik potansiyel N²/R²=(xN)²/b² ile belirlenir. h=xN için h′=N+xN_x>1/25 tam aralıkta kesin olarak kanıtlandı. Boğaz dışında ışık halkası yoktur; tek dairesel null halka boğazdadır ve radyal foton hareketi bakımından kararsızdır. Bu jeodezik kararsızlık, uzay-zaman pertürbasyonlarının kararlılık teoremiyle farklı bir kavramdır.

\[p_c=\frac{b}{N(1)}=3.1867219914\times10^9\ \mathrm m,\qquad p_c/b=1.593360995718393\ldots\]

Geometrik asimptotik kütle uzunluğu her iki uçta μ=GM_geo/c²=b/4=5×10⁸ m'dir. Aynı μ ile Schwarzschild kritik etki parametresi 3√3 μ olduğundan:

\[\boxed{p_{c,\mathrm{R16}}/p_{c,\mathrm{Schw}}=1.22656986639235\ldots}\]

Böylece optik geçiş/geri saçılma sınırı yaklaşık %22.657 daha büyüktür. p<p_c gelen ışık diğer uca geçer; p>p_c aynı uca saçılır; p=p_c kritik asimptotik null yörüngedir. Kara delikte eşik altı ışık yakalanır. Kritik etki parametresi tek başına karanlık bir gölge ya da gözlenen parlak halka büyüklüğü değildir: diğer ucun aydınlatması ve emisyon/soğurma modeli gerekir. Uzak gözlemci için açısal kritik ölçek θ_c≈p_c/D olarak mesafeye bağlı sunulabilir; burada mesafe veya gerçek bir kaynak atanmadı.

Boğazdaki null halkanın asimptotik koordinat periyodu 2πp_c/c=66.788754221 s'dir. Bu sayı kuazinormal mod frekansı veya dalga yankısı öngörüsü değildir.

Yedi aynı-etki-parametreli saçılma hesabı p/p_c=1.01,1.05,1.1,1.5,2,5,10 değerlerinde tamamlandı; R16 ve aynı μ'lü Schwarzschild için sapma açıları R16_SCATTERING.csv içinde verilir. İki ayrı kuadratür biçimi ve 50/80 basamak hesapları karşılaştırıldı.

## 5. Aynı uç noktalar için ışık zamanı farkı

Sonlu-etki-parametreli tabloda farklı sapma açılarının uç noktaları farklılaşabileceğinden bu süre farkları doğrudan aynı-kaynak/gözlemci gecikmesi olarak adlandırılmaz. Ayrıca aşağıdaki sabit sınır-değer deneyi çözüldü:

- Kaynak ve gözlemci aynı asimptotik tarafta, ikisi de R=20b areal yarıçapında.
- Aralarındaki açısal ayrım Δφ=π; simetrik, ek tur atmayan dal seçildi.
- Her metrikte aynı uç noktaları birleştiren etki parametresi ayrı çözüldü.

| Nicelik | R16 | Eş geometrik kütleli Schwarzschild |
|---|---:|---:|
| p/b | 3.6707724657 | 3.5677958670 |
| Asimptotik-normalize ışık zamanı | 285.55932436 s | 285.32155045 s |
| Statik gözlemci öz-saat süresi | 281.96427004 s | 281.73245726 s |

Asimptotik zaman farkı **0.23777390711 s**, her metriğin kendi statik gözlemci saatinde fark **0.23181278000 s** bulunur. Bu özel sınır-değer düzeninin öngörüsüdür; geniş bir astrofiziksel Shapiro gecikmesi sınırı veya gözlenmiş bir fark değildir. Karşı uçlar R=20b arasındaki radyal ışık geçiş süresi ayrıca 290.13177928 s'dir.

## 6. Aynı metriğin statik zayıf alan açılımı

İzotropik yarıçap ρ, dρ/ρ=dR/(R√B) ile tanımlandı. U=μ/ρ olmak üzere:

\[ds^2=-A(U)c^2dt^2+C(U)(d\rho^2+\rho^2d\Omega^2),\]
\[A=1-2U+2\beta_{\rm eff}U^2+O(U^3),\qquad C=1+2\gamma_{\rm eff}U+\tfrac32\delta_{\rm eff}U^2+O(U^3).\]

\[\gamma_{\rm eff}=1,\qquad \beta_{\rm eff}-1=\frac{4Q}{2-a}\simeq2.00000001\times10^{-60},\]
\[\delta_{\rm eff}-1=\frac a6-\frac{4Q(a+2)}{3(2-a)}\simeq1.6666666667\times10^{-9}.\]

Bu katsayılar tek statik R16 metriğinin öncü dış-alan biçiminin GR biçimine çok yakın olduğunu gösterir. Üçüncü mertebe katsayıları güçlü-alan ayrışmasının sürdüğünü gösterir. Bu, kuramın genel kaynaklar için tam PPN çözümü değildir; tercihli-çerçeve parametreleri, ölçülen Newton sabitinin genel kaynak kalibrasyonu, kompakt cisim duyarlılıkları, ikili radyasyon ve bütün gözlemsel kısıtlara uyum ayrıca ele alınmalıdır. İki-türevli yerel tensor bloktaki ışık-konisi eşitliği tam sonlu-frekans dispersiyonu yerine kullanılmadı.

## 7. Doğrulama ve kalan iş

- Donmuş kaynak SHA-256: 3b3d9a62650efb5ed52bac2e3088f3a4be9a157ed2ffc2726c30a16149a520f2.
- Tam radyal gelgit sınırı: kesin rasyonel polinom/Bernstein kanıtı.
- Işık halkasının yeri ve tekliği: kesin rasyonel polinom işaret kanıtı.
- Statik asimptotik katsayılar: kesin sembolik koordinat dönüşümü.
- Sayısal süreler/sapmalar: yüksek hassasiyet ve bağımsız değişken dönüşümleriyle yakınsama doğrulaması; dışa yuvarlanan integral aralık sertifikası değildir.
- Ayrı inceleme: 12 kontrol, bütün 15 Bernstein sertifikasının yeniden kurulması, koordinat Riemann kontrolü ve farklı areal-yarıçap kuadratürü.

Bu adımda ilk nicel geodezik gözlem öngörüleri ve açık bir radyal geçiş senaryosu elde edildi. Gözlemsel kabul için gerçek kaynak/uzaklık/emisyon geometrisiyle mercek haritası ve veri karşılaştırması; kuramın genel kaynaklı zayıf-alan/yayılım denetimi; mühendislik iddiası için tam yolcu/araç bütçesi kalan işlerdir. Önceki küresel doğrusal enerji/orbital kararlılık sonucu aynen korunur; doğrusal olmayan kararlılık iddia edilmez.

## Kaynaklar

1. R. Shaikh, P. Banerjee, S. Paul, T. Sarkar, Strong gravitational lensing by wormholes, JCAP 07 (2019) 028, doi:10.1088/1475-7516/2019/07/028. https://arxiv.org/abs/1905.06932 (v3, 2023). Genel null-jeodezik/boğaz merceklenmesi çerçevesi.
2. C. M. Will, The Confrontation between General Relativity and Experiment, Living Reviews in Relativity 17, 4 (2014), doi:10.12942/lrr-2014-4. https://arxiv.org/abs/1403.7377. PPN tanımları ve tercihli-çerçeve parametrelerinin ayrı rolü.

Yeni R16 sayıları ve kesin eşitsizlikler bu pakette hesaplandı; bu kaynaklardan alınmış sonuçlar değildir.

