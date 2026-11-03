# R16 — geçiş ve ilk gözlemsel öngörüler

Önce R16_GOZLEM_GECIS_SONUCLARI.md dosyasını okuyun. Hesaplar burada tamamlandı ve bağımsız biçimde doğrulandı; bu sonuçları kullanmak için yeni bir Windows çalıştırması gerekmez.

Paket, sabit R16'nın normal madde/geometri/kararlılık kayıtlarını değiştirmeden radyal geçiş, kesin gelgit sınırı, null-geodezik merceklenme ve tek statik metriğin zayıf-alan açılımını ekler.

İçerik:

- travel/: iki açık radyal geçiş, 15 kesin Bernstein sertifikası, bağımsız Riemann kontrolü.
- light/: kritik ışık parametresi, yedi saçılma örneği, diğer uca geçen ışınlar ve sabit uçlu ışık-zamanı karşılaştırması.
- weakfield/: kesin izotropik asimptotik açılım.
- review/: bağımsız sembolik ve farklı değişken dönüşümlü sayısal inceleme.
- frozen/: özgün geometri kaynağının SHA ile sabitlenmiş kopyası.
- figures/: PNG ve SVG araştırma şekilleri; MAKE_FIGURES.py ile tekrar üretilebilir.
- RUN_STATUS.json ve LOGS/: bu paketin kaynak yollarıyla yapılan başarılı yerel bütünleşik tekrar.

Tekrar üretim için Python 3.11+ x64 ile NumPy, SciPy, SymPy ve mpmath gerekir. Yeni bilim hesabı için internet veya paket kurulumu yapılmaz. Şekil üretimi ayrıca Matplotlib ister; bilimsel tekrar Matplotlib gerektirmez.

Komut: python RUN_ALL.py

Windows'ta mevcut bilimsel Python'u seçen DOGRULA_R16_GECIS_GOZLEM.ps1 de bulunur. Aşağıdaki tek blok, İndirilenler'deki bu ZIP'i otomatik açıp o çalıştırıcıyı başlatır. Bu isteğe bağlı yeni hesap tekrarıdır; önceki 17 aşamalı kararlılık kanıtını tekrar çalıştırmaz.

```powershell
& {
 $ErrorActionPreference='Stop'
 $Folders=Get-ItemProperty 'HKCU:\Software\Microsoft\Windows\CurrentVersion\Explorer\User Shell Folders'
 $Downloads=[Environment]::ExpandEnvironmentVariables($Folders.'{374DE290-123F-4565-9164-39C4925E467B}')
 if(-not $Downloads){$Downloads=Join-Path $env:USERPROFILE 'Downloads'}
 $Zip=Get-ChildItem -LiteralPath $Downloads -Filter 'R16_GECIS_GOZLEM_R1_20261030*.zip' -File | Sort-Object LastWriteTime -Descending | Select-Object -First 1
 if(-not $Zip){throw 'R16_GECIS_GOZLEM_R1_20261030 ZIP dosyasi Indirilenler klasorunde bulunamadi.'}
 $Target=Join-Path ([Environment]::GetFolderPath('Desktop')) ('R16_GECIS_GOZLEM_'+(Get-Date -Format 'yyyyMMdd_HHmmss_fff'))
 Expand-Archive -LiteralPath $Zip.FullName -DestinationPath $Target
 $Run=Join-Path $Target 'R16_GECIS_GOZLEM_R1_20261030\DOGRULA_R16_GECIS_GOZLEM.ps1'
 if(-not (Test-Path -LiteralPath $Run -PathType Leaf)){throw 'Beklenen paket yapisi bulunamadi.'}
 & (Join-Path $env:SystemRoot 'System32\WindowsPowerShell\v1.0\powershell.exe') -NoProfile -ExecutionPolicy Bypass -File $Run
 if($global:LASTEXITCODE -ne 0){throw 'Yeni hesap tekrari tamamlanmadi; ekrandaki kaydi inceleyin.'}
}
```

Windows çalıştırıcısının yerel Windows denemesi bu yeni pakette yapılmadı. Bilimsel Python kodu, taşınabilir paket yollarıyla baştan sona başarıyla çalıştırıldı. Önceki tam kararlılık paketi ise kullanıcının Windows dönüşüyle zaten doğrulandı.

Kapsam: ideal minimal test cismi, radyal jeodezik, geometrik optik ve statik dış-alan katsayıları. Gerçek gözlemsel veri uyumu, tüm kuram PPN parametreleri, dalga yayılımı ve eksiksiz insan güvenliği bu sonuçların kapsamına dahil değildir.

