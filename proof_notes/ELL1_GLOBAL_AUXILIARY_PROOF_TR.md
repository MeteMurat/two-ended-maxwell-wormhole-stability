# Sabit R16: polar ell=1 yardımcı operatörünün iki uçlu global tersi

29 Ekim 2026. Birimler F=b=1. Eylem, geometri, Maxwell yükü ve dokuz donmuş bilimsel kaynak değişmemiştir.

## Kanıtlanan önerme ve kapsam

R25F-1'de türetilen statik yardımcı Hessian'ın `(zeta,n)` bloğunu, önceki kompakt-gösterge diliminde, uç kaynakları/yükleri sabit tutulan doğal sonlu enerji alanında ele alıyoruz. Boğaz düzgün proper-radial koordinatın r=0 noktasıdır. Her iki asimptotik uç ve boğaz birlikte alındığında:

**Polar ell=1 yardımcı bağlı operatör, radyal tek ve radyal çift yansıma sektörlerinin her ikisinde bounded inverse'a sahiptir.**

Buradaki radyal yansıma, açısal axial/polar parite değildir. Bu sonuç tam fiziksel gravitasyon–Maxwell Dirac bölümünü, diğer düşük multipolleri, fiziksel polar enerji işaretini veya doğrusal evrimin kararlılığını kanıtlamaz.

Alan, boğazda bağımsız bir zeta''(0)=0 koşulu eklenmeden, donmuş doğal grafik normunda düzgün kompakt alanların tamamlanmasıyla tanımlanır. İzinli sonlu enerjili kesirli boğaz dalları bu tamamlamadan çıkarılmaz.

## 1. Bütün yarım-köprüde pozitif grafik bloğu

Gerçek simetrik enerji polarizasyonu B olsun. Burada kuadratik enerji katsayısının literal ikinci varyasyon Hessianı 2B'dir; terslenebilirlik bu pozitif sabit çarpandan etkilenmez. Verilen norm sınırları B normalizasyonundadır. Lapse değişkenini v=n+zeta olarak değiştiriyoruz. Pozitif aday diagonal blok:

    G[zeta] = B[(zeta,-zeta),(zeta,-zeta)].

Pozitif doğal referans normu:

    Gref[zeta] = integral R^2 [16w zeta_rr^2 + f zeta_r^2 + x^2 zeta^2
                   +c1(deltaC1)^2+c2(deltaC2)^2+cJ(deltaR)^2] dr.

Burada x=b/R, `c1=(8/5)sigma`, `c2=sigma/1000`, `cJ=eta0 sigma`; tüm katsayılar R16'nın sabit katsayılarıdır. Kısmi integrasyon sınır akıları korunarak gerçek formdan türetilen, bütün `0<x<=1` aralığında geçerli eşitsizlik:

    G[zeta] >= (1/6) Gref[zeta].

İspatın hesap kısmı, z=sqrt(1-x), zeta=sqrt(x)V dönüşümünden sonra `dF/dz` eklenmesiyle elde edilen rasyonel polinom-matris sertifikasıdır. F, sabitlenmiş üç polinom katsayılı bir sınır akısıdır. Önce sayısal bir optimizasyonla aday bulunmuş, ardından adayın katsayıları rasyonelleştirilmiş ve **bağımsız kesin doğrulama** yapılmıştır. Optimizasyonun örneklenmiş özdeğerleri ispatta kullanılmaz.

Son doğrulamada 41. derece Bernstein matrisleri, adaptif tam aralık bölünmesi, tüm asal minörler için kesin tam sayı aritmetiği ve sigmoidin dışa yuvarlanan sınırları kullanılır. Pozitif C2 karesi alt sınırı kurarken düşürülür; gerçek eylemden çıkarılmaz. `G_lower >= (1/6)Gref_without_C2` ve C2>=0 birlikte yukarıdaki tam Gref eşitsizliğini verir.

Ortak payda `0<x<=1` üzerinde pozitiftir. x=0 asimptotik uçtur; çekirdek eşitsizliği önce kompakt alanlarda, sonra doğal norm tamamlamasında kullanılır. Boğazdaki polinom-matris kongruansının dejenere olması tek noktada yeni bir alan koşulu doğurmaz; iç aralıktaki eşitsizlik ve süreklilik yeterlidir.

## 2. Sıfır boğaz izli lapse bloğu

P[n]=-B[(0,n),(0,n)]. `n(0)=0` proper-r boğaz koşulunda tam donmuş katsayılardan:

    phi(x)=exp(3x)*sqrt(Bgeom(x)),

    P[n] = integral h sqrt(Bgeom) phi^2 |(n/phi)_x|^2 dx
         + integral [(1-sigma/2)r0+2h/x^2]/sqrt(Bgeom) |n|^2 dx.

Burada `r0>6`, `h>0` ve `0<=sigma<=1`. `r0>6` ve aşağıdaki türev kontrolü, rasyonel Bernstein sınırlarıyla bütün [0,1] üzerinde doğrulanmıştır:

    integral R^2 h |n_r|^2 dr <= 5 P[n].

Sınır akısı düzgün sıfır boğaz izli çekirdekte boğazda kaybolur: tek düzgün n için n=O(sqrt(1-x)), çift düzgün sıfır-izli n için n=O(1-x). Akı sırasıyla O(sqrt(1-x)) ve O((1-x)^(3/2)) olur. Asimptotik uçta kompakt çekirdekte sıfırdır. Kimlik pozitif form tamamlamasına yoğunlukla uzatılır.

## 3. Döngüsel olmayan bağlı ters

`v=n+zeta` koordinatlarında, uygun sıfır boğaz izli alanlarda gerçek form:

    B' = [[G, C], [C*, -P]].

Karışık C bloğu süreklidir. Kompakt bölgede doğal H2/H1 kontrolleri ve sınırlı katsayılar; dış bölgede sınır akısı korunarak yapılan kısmi integrasyon ve donmuş sonlu asimptotik katsayılar bunu verir. C2'nin üçüncü-türev karesi lapse ile karışmaz. J karışımında `integral R^2 eta M^2 v^2 <= P[v]` doğrudan ikinci adımdan gelir. Geri kalan dış gradyan karışımlarında f>0 ve h(0)=10^-8>0 sonlu Cauchy–Schwarz sabitleri sağlar.

`T(zeta,v)=(zeta,-v)` seçimiyle karışım tam olarak iptal olur:

    B'(u,Tu)=G[zeta]+P[v]
            >= (1/6)Gref[zeta]+(1/5)Dn[v]
            >= (1/6)||u||_X^2,
    ||u||_X^2=Gref[zeta]+Dn[v], Dn=integral R^2 h v_r^2 dr.

T, X normunda izometridir. Böylece `B'(u,Tw)` bounded ve koersif bir formdur; Lax–Milgram ile gerçek sürekli ters vardır. Bu adımda bilinmeyen tersin varlığı veya sonlu Galerkin boşluğu varsayılmaz.

Bu sonuç:

- Radyal tek sektörde bütün köprü yardımcı operatörünü kapsar; zeta(0)=n(0)=0 pariteden gelir.
- Radyal çift sektörde boğazdaki zeta ve n değerleri sıfıra sabitlenen global alt problemi kapsar. zeta_r(0)=0 çift yansımanın doğal H2 izidir; zeta''(0) sıfıra zorlanmaz.

## 4. Çift sektörde serbest boğaz izinin kapanması

Çift sektörde G, boğaz değeri serbest bütün zeta alanlarında pozitiftir. Önce bu pozitif blok elimine edilir:

    W[v]=N[v]-<Cv,G^(-1)Cv>, N=-P on the zero-trace subspace.

`v(0)=0` altuzayında W<=-P, dolayısıyla negatif koersiftir. Serbest tek iz `v(0)` için skaler Schur değeri:

    F = max_{v(0)=1} W[v].

Uygun tek bir v_trial, herhangi bir zeta_trial ve `n_trial=v_trial-zeta_trial` seçimi yeterlidir. `r=G zeta_trial+C v_trial` ile tam özdeşlik:

    W[v_trial]=Q_trial-<r,G^(-1)r>.

Bu nedenle:

    F >= Q_trial - 6 ||r||_(Gref*)^2.

Arb aralık hesabı bu iki integrali ve tüm uçları dışa yuvarlanarak sınırlar. Yaklaşık alan/akı yalnız aday seçmek içindir. Aday katsayıları tam ikili rasyoneller, kesirli üs ise açıkça kaydedilmiş izinli bir rasyoneldir; özdeğer veya indicial kök olduğu varsayılmaz.

### Sürekli artık için kullanılan tam temsil

Boğazdan sonsuza z aralığında, grafik yönündeki artık:

    r(eta)=integral [F0 eta+F1 eta_z+F2 eta_zz+F3 eta_zzz] dz.

`kappa=F2-(F3)_z` ve boğazda theta(0)=0 olan sabit, parça-kübik Hermite akısı theta için:

    r(eta)=integral [(F0-theta_z)eta
                    +(F1-kappa_z-theta)eta_z] dz.

F3 akısı boğazda ve dış uçta sıfırdır; çift testin eta_z(0)=0 izi korunur. Hermite akısı süreklidir, düğümlerde ek noktasal kaynak üretmez. Kompakt çekirdekte dış uç sınırları sıfırdır; sonuç enerji normuna uzanır.

Gref, `integral eta^2/alpha + (R^2 f alpha) eta_z^2 dz` formunu kontrol ettiğinden:

    ||r||_(Gref*)^2 <= integral [alpha(F0-theta_z)^2
                          +(F1-kappa_z-theta)^2/(R^2 f alpha)] dz.

Bu sınırın integrali Arb Taylor serileri ve Simpson kalan terimiyle doğrulanmıştır. z=0'ı içeren hücrede, izinli kesirli dalın yüksek türevlerini gerektirmeyen doğrudan aralık sınırı kullanılır. Sigmoidin düz uçlarında türev sınırları kompleks Cauchy diskiyle elde edilir; diğer hücrelerde türevler Arb serileriyle dışa yuvarlanır.

Son kesin rasyonel kayıtların ondalık gösterimleri:

    136.243712102750... < Q_trial < 136.243747761485...
    ||r||_(Gref*)^2 < 14.762666900853...
    F > 47.667710212874... > 47 > 0.

Bunlar boyutsuz yardımcı form sayılarıdır; fiziksel enerji, özfrekans veya büyüme zamanı değildir. W'nin sıfır-izli negatif tersi ve F>0 birlikte serbest-izli W'nin, ardından tam çift yardımcı bloğun bounded inverse'ını verir.

## Sonuç ve açık kalan fizik

**Polar ell=1, sabit uçlu statik kompakt-gösterge yardımcı bloğunda iki uçlu global ters her iki radyal yansımada elde edilmiştir.**

Açık kalanlar: diğer düşük-multipol bağlı yardımcı tersleri; gerçek Maxwell/yük/gauge Dirac bölümü; ell=0 kappa0 işareti; bütün fiziksel polar enerjinin işareti; global doğrusal evrimin iyi konulmuşluğu ve kararlılığı. Bu teorem bunları kendiliğinden kapatmaz. Yeni eylem terimi veya fiziksel parametre değişikliği yoktur.
