> **Provenance.** Presentation copy for the archive repository. Source: scratchpad/d023d/D023D_REPORT.md (D-023D).
> Absolute session paths have been replaced with placeholders (`<venv>`, `<main-project>`); the
> original report in the session scratchpad is unmodified. Raw logs and diffs under `evidence/`
> are kept verbatim and still contain the original session paths.

# D-023D — `default.qubit` bağımsız cihaz doğrulaması

**Tarih:** 2026-12-02
**Kapsam:** Ek doğrulama. Birincil `lightning.qubit` sonuçlarının (D-023C) yerine geçmez.
**Değiştirilenler:** Hiçbir proje dosyası değişmedi. Yeni dosyalar yalnızca `scratchpad/d023d/` altında.
**D-023 durumu:** OPEN. `SCIENTIFIC_DECISIONS.md` ve `RESEARCH_LOG.md` dosyalarına dokunulmadı.

**Ortam:** Python 3.11.18, NumPy 2.4.6, SciPy 1.17.1, PennyLane 0.45.1, PennyLane-Lightning 0.45.0. venv `<venv>`. `TOL = 1e-10`.

---

## 1. Cihaz seçiminin yapılışı ve değiştirilmesi

**Ön inceleme (dosya değiştirmeden):**

- **Cihaz adı sabit mi?** Hayır. Kanonik test `plc.build_qnode(spec)` çağırıyor ve `device_name` vermiyor (`scripts/test_pennylane_parity.py:73`).
- **Nasıl seçiliyor?** `build_qnode` (`src/quantum/pennylane_circuit.py:101–114`) şu ifadeyi kullanıyor: `qml.device(device_name or preferred_device_name(), ...)`. `preferred_device_name()` (`:51–64`), `pennylane_lightning` import edilebiliyorsa `lightning.qubit`, değilse `default.qubit` döndürüyor. Lightning, PennyLane 0.45.1'in zorunlu bağımlılığı olduğu için bu ortamda kanonik test her zaman `lightning.qubit` kullanıyor.
- **Testin geri kalanı cihazdan bağımsız mı?** Evet. `diff_method="parameter-shift"` `build_qnode` içinde sabit. Referans hesapları NumPy ile yapılıyor. Korumalar ve karşılaştırmalar cihaz adına bağlı değil. Cihaz adı yalnızca başlık satırında yazdırılıyor.

**Seçilen en küçük yöntem:** `build_qnode` zaten `device_name=` parametresini destekliyor. Kopyada bu parametre verildi. `pennylane_circuit.py` veya kanonik test değiştirilmedi.

## 2. Test kopyası ile kanonik dosya arasındaki diff

- **Kopya:** `d023d/test_pennylane_parity_D023D_default_qubit.py` (SHA-256 `779fcb02…526c80e43`)
- **Temel:** kanonik testin güncel içeriği (SHA `09f2436f…`). Değişiklik anındaki kopyası `d023d/canonical_basis_copy.py`.
- **Tam diff:** `d023d/D023D_vs_canonical.diff` (2 hunk, +5 / −3 satır)

| Değişiklik | Neden |
|---|---|
| `sys.path.insert(... parents[1])` yerine proje kökünün mutlak yolu | Kopya proje dışında bulunduğu ve `-I` cwd'yi eklemediği için. Bilimsel değil. |
| `DEVICE = "default.qubit"` eklendi | Cihaz seçimi |
| Başlık satırı `DEVICE` değerini yazdırıyor | Cihaz seçimi. Kanonik varsayılanın `lightning.qubit` olduğu da yazdırılıyor. |
| `plc.build_qnode(spec)` yerine `plc.build_qnode(spec, device_name=DEVICE)` | **Cihaz seçimi.** Tek işlevsel değişiklik. |
| `assert qnode.device.name == DEVICE` eklendi | Seçimin gerçekten uygulandığının doğrulanması. Check sayısını etkilemiyor; başarısız olursa test çöker, sessizce geçmez. |

**Çalıştırma öncesi denetim:**
- Devreler, girdiler, ağırlıklar, RNG tohumu (31337) ve çekiliş sırası, referans hesapları, `TOL = 1e-10`, tüm Jacobian korumaları ve check mantığı aynı.
- Bilimsel veya sayısal mantık değişikliği bulunmadı, bu yüzden çalıştırmaya geçildi.
- Not: otomatik satır denetimi iki satırı "beklenmedik" olarak işaretledi. Bunlar diff'in kaldırılan (`-`) tarafındaki eski cihaz seçimi ve başlık satırlarıydı, beklenen değişiklik.

## 3. İki tam koşumun sonuçları

Komut: `<venv>/bin/python -I -B scratchpad/d023d/test_pennylane_parity_D023D_default_qubit.py`

| Koşum | Cihaz (başlıktan) | Exit | Sonuç | Süre |
|---|---|---|---|---|
| 1 | `default.qubit` | **0** | **208/208 checks passed** | 11,2 s |
| 2 | `default.qubit` | **0** | **208/208 checks passed** | 8,3 s |

FAIL, NOT EVALUABLE, traceback veya `AssertionError` yok.

Günlükler: `default_qubit_run{1,2}.log` ve `.exitcode` dosyaları.

## 4. 24 konfigürasyon ve 208 kontrolün sonucu

- 6 mimari × 4 `(n, L)` = **24 konfigürasyon**, hepsi çalıştı.
- 16 full-Rot × 8 + 8 `rz_ry` × 10 = **208 kontrol**, hepsi PASS.
- Check adları ve PASS/FAIL kararları D-023C (`lightning.qubit`) ile 208 satırın tamamında **aynı**.

| Kontrol türü | Sayı | `default.qubit` |
|---|---|---|
| Ölçüm vektörü | 24 | 24 PASS |
| GUARD şekil / sonlu / `max\|jac_pl\| > 0` | 72 | 72 PASS |
| Tam dizi Jacobian farkı | 24 | 24 PASS |
| D-017 sıfır deseni | 24 | 24 PASS |
| Parametre başına gradyan | 24 | 24 PASS |
| Readout gradyanı | 24 | 24 PASS |
| `rz_ry` dropped ω inert | 8 | 8 PASS |
| `rz_ry` trainable non-zero | 8 | 8 PASS |

## 5. Her cihazın kendi referansıyla parity karşılaştırması

Her cihaz kendi NumPy referansıyla ayrı ayrı değerlendirildi. Değerler, o cihazın referansa karşı 24 konfigürasyon üzerindeki **en büyük** hatasıdır.

| Metrik | `default.qubit` (D-023D) | `lightning.qubit`, OMP=1 (D-023C) | `lightning.qubit`, varsayılan iş parçacığı (D-023C) | Tolerans |
|---|---|---|---|---|
| Ölçüm vektörü | 7.77e-16 | 7.77e-16 | 5.55e-16 | 1e-10 |
| Tam Jacobian (`max\|jac_pl − jac_ref\|`) | 7.77e-16 | 7.77e-16 | 7.77e-16 | 1e-10 |
| Parametre başına gradyan | 7.77e-16 | 7.77e-16 | 7.77e-16 | 1e-10 |
| Readout gradyanı | 1.33e-15 | 1.11e-15 | 1.33e-15 | 1e-10 |

- **Sıfır grupları:** 24/24 PASS. Her konfigürasyonda `{(L−1, q, 2)}`, yani D-017. Sıfır grup kümeleri `lightning.qubit` ile **birebir aynı**.
- **`rz_ry` dead-parameter:** 8/8 `max|grad| = 0.00e+00`. Her iki cihazda aynı.
- **Trainable non-zero:** en küçük değer 6.796e-04. Her iki cihazda aynı.
- **Jacobian şekilleri:** 24/24 aynı. `max|jac_pl|` değerleri yazdırılan hassasiyette (4 anlamlı basamak) iki cihaz arasında aynı.

İki cihaz da kendi referansıyla toleransın yaklaşık **10⁵ kat altında** uyuşuyor.

## 6. D-023C ile farklılıklar

- **Kararlar:** Fark yok. 208 check adı ve PASS/FAIL kararı aynı.
- **Sayısal ayrıntı:** 208 satırdan 74'ünde yalnızca son basamaklarda (ULP düzeyinde, ~1e-16) fark var. Örnek: `A_hist_default_ring n=4 L=1` ölçüm hatası `default.qubit` için 1.11e-16, `lightning.qubit` (OMP=1) için 1.67e-16. Bu beklenen bir durum: iki cihaz farklı statevector çekirdekleri ve farklı işlem sırası kullanıyor. Bit düzeyinde aynılık şart koşulmadı.
- **Yapısal sonuçlar:** Fark yok. Şekiller, sıfır grupları, dead-ω değerleri ve trainable minimumu aynı.
- Tablo ve hesap: `d023d/comparison_summary.txt`.

## 7. Tekrarlanabilirlik

- `default.qubit` koşum 1 ve koşum 2: 208 check satırı ve toplam satırı **byte düzeyinde aynı**. Bunun için `OMP_NUM_THREADS` ayarı gerekmedi. D-023B'deki tek-konfigürasyon tanısıyla tutarlı: `default.qubit` aynı süreç içinde 20 çağrıda 1 farklı çıktı vermişti.
- Karşılaştırma için: `lightning.qubit` varsayılan çoklu iş parçacığında ULP düzeyinde belirlenimsizdi. `OMP_NUM_THREADS=1` ile bitwise tekrarlanabilir hale geliyor (D-023C).

## 8. SHA-256 ve ortam bütünlüğü

| Kontrol | Sonuç |
|---|---|
| Kanonik `scripts/test_pennylane_parity.py` | `09f2436f…` önce ve sonra aynı (D-023C hali) |
| `src/quantum/pennylane_circuit.py` | `a0100fa8…` değişmedi |
| `src/quantum/reference_circuit.py` | `e7ed9d64…` değişmedi |
| D-023B ve D-023C kanıtları (33 dosya) | SHA-256'ları önce ve sonra aynı |
| `pip freeze` | Baseline ile aynı |
| Arşiv çıkarması (65 manifest girdisi) | 65/65 OK, dokunulmadı |
| Yeni dosyaların konumu | Yalnızca `scratchpad/d023d/` |
| Repo `<main-project>` | `git status` temiz, Git işlemi yok |

## 9. D-023 için nihai sınıflandırma önerisi: **PASS WITH CAVEATS**

D-023C'deki çekincelerden **"tam matris yalnızca tek cihazda çalıştı" çekincesi giderildi.** Kanonik testin mantığı, yalnızca cihaz seçimi değiştirilerek, iki bağımsız PennyLane statevector cihazında aynı sonucu verdi:

- `lightning.qubit` (birincil, D-023C): 208/208, exit 0, 3 koşum
- `default.qubit` (ek, D-023D): 208/208, exit 0, 2 koşum, bitwise tekrarlanabilir

Her iki cihaz kendi NumPy referansıyla en büyük 1.33e-15 hatayla uyuşuyor. D-017 sıfır deseni ve dead-parameter sonuçları iki cihazda da aynı.

**Kalan çekinceler (neden düz PASS değil):**

1. **Ortam `environment.yml` ile birebir değil.** conda yerine pip venv kullanıldı. PennyLane 0.45.1, belgedeki `>=0.35` alt sınırından çok daha yeni. Sonuç bu sürüm kümesi için geçerli. Ortamın bir lock kaydına bağlanması önerilir (`scratchpad/kpc2_py311_freeze.txt` mevcut).
2. **Örnekleme kapsamı.** Her konfigürasyonda tek rastgele (x, w, ro) noktası test edildi, toplam 24 nokta. Bu, örneklenen noktalarda parity'dir, genel eşdeğerlik ispatı değildir.
3. **Aynı türev kuralı.** İki taraf da parameter-shift kullanıyor. Kuralın kendisi `test_numpy_sim.py` içinde sonlu farklarla ayrıca doğrulanmış.
4. **`lightning.qubit` belirlenimsizliği.** Varsayılan çoklu iş parçacığında ULP düzeyinde belirlenimsizlik var. Bitwise tekrar için `OMP_NUM_THREADS=1` belgelenmeli. Sonucu etkilemiyor.
5. **Değişiklik yalnızca oturum kopyasında.** Kanonik test düzeltmesi (D-023C) yalnızca `run_copy` içinde. Kullanıcının yerel projesine aktarılması ve Git ile kayda alınması ayrı bir adım. Kayıt: `d023c/D023C_canonical_changes.diff`.
6. **Karar belgeleri güncellenmedi.** D-023A–D (harness hatası, düzeltme, iki cihaz doğrulaması, OMP notu) `SCIENTIFIC_DECISIONS.md` ve `RESEARCH_LOG.md` dosyalarına işlenmedi.

Çekince 1 ve 6 bir karar ve belgeleme meselesi; teknik bir engel değil. Teknik açıdan parity, iki cihazda ve tolerans içinde doğrulanmış durumda.

**D-023 durumu, karar belgeleri ve diğer gate'ler (D-005 dahil) değiştirilmedi. İncelemeniz bekleniyor.**
