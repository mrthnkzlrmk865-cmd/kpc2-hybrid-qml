> **Provenance.** Presentation copy for the archive repository. Source: scratchpad/d023b/D023B_REPORT.md (D-023B).
> Absolute session paths have been replaced with placeholders (`<venv>`, `<main-project>`); the
> original report in the session scratchpad is unmodified. Raw logs and diffs under `evidence/`
> are kept verbatim and still contain the original session paths.

# D-023B — Düzeltilmiş PennyLane Jacobian parity testi: sonuç raporu

**Tarih:** 2026-12-02
**Kapsam:** Yalnızca D-023 ortam/parity doğrulaması. Eğitim, ChEMBL, veri toplama, Git işlemi veya karar belgesi değişikliği yok.
**Önemli:** Buradaki bütün sonuçlar **düzeltilmiş test kopyasına** aittir. Projedeki orijinal `scripts/test_pennylane_parity.py` değiştirilmedi ve hâlâ exit 1 ile başarısız olur (D-023A).
**D-023 durumu:** OPEN. Bu rapor durumu değiştirmez; sınıflandırma önerisi kullanıcı incelemesine sunulur.

Ortam: Python 3.11.18, NumPy 2.4.6, SciPy 1.17.1, PennyLane 0.45.1, PennyLane-Lightning 0.45.0, venv `<venv>` (system-site-packages kapalı). Birincil cihaz: `lightning.qubit`. Tolerans: `1e-10` (değiştirilmedi).

---

## 1. Oluşturulan test kopyasının yolu

| Dosya | Açıklama |
|---|---|
| `scratchpad/d023b/test_pennylane_parity_D023B_corrected.py` | Düzeltilmiş kopya, SHA-256 `bca6043f…a36823e3e` |
| `scratchpad/d023b/test_pennylane_parity_original_copy.py` | Orijinalin birebir kopyası (diff tabanı), SHA-256 `d39ae7ff…` = orijinal |
| `scratchpad/d023b/D023B_changes.diff` | Orijinal → düzeltilmiş tam unified diff |

Çalıştırma komutu (birincil):
```
<venv>/bin/python -I -B \
  scratchpad/d023b/test_pennylane_parity_D023B_corrected.py \
  scratchpad/run_copy  scratchpad/d023b/results_runN.json
```

## 2. Uygulanan en küçük kod değişikliği

Tam diff: `D023B_changes.diff`. Değişiklikler:

**(a) Proje kökü.** Kopya proje dışında olduğu için `parents[1]` yerine `argv[1]` kullanılıyor. İsteğe bağlı `argv[2]` JSON kayıt yolu.

**(b) Jacobian yolu (D-023A düzeltmesi).**
```python
# orijinal
jac_pl = np.array(qml.jacobian(lambda ww: np.array(qnode(x, ww)))(w))
# düzeltilmiş
wt = pnp.array(w, requires_grad=True)
jac_pl = np.asarray(qml.jacobian(lambda ww: pnp.stack(qnode(x, ww)))(wt))
```
`wt` ile `w` aynı değerleri taşır. Referans hesapları hâlâ düz `w` kullanıyor.

**(c) Eklenen korumalar.** Her konfigürasyon için:
- `GUARD jacobian shape == (n, L, n, 3)`
- `GUARD jacobian finite` (NaN veya Inf yok)
- `GUARD max|jac_pl| > 0` (`> 1e-10` olarak uygulandı)
- `full-array jacobian diff`: her ağırlık slotu için referans Jacobian'ı `grad_observables` ile aynı `(i, l, q, k)` düzeninde kurup `max|jac_pl − jac_ref| < 1e-10` kontrolü
- `zero pattern vs D-017`: her `(l, q, k)` grubunun gözlenebilirler üzerindeki `max|.|` değeri. Sıfır gruplar kümesi hem PennyLane'de hem referansta tam olarak `{(L−1, q, 2)}` olmalı.
- `rz_ry` mimarilerinde ek olarak: `GUARD every trainable parameter has non-zero gradient`

Korumalardan biri başarısız olursa bağımlı karşılaştırmalar **atlanmaz**. "NOT EVALUABLE" etiketiyle FAIL olarak kaydedilir.

**(d) Kayıt.** Konfigürasyon başına sonuçlar JSON'a yazılıyor.

**Değişmeyenler:**
- `ARCHITECTURES` ve `((4,1),(4,2),(5,3),(6,2))` listesi
- RNG tohumu 31337 ve çekiliş sırası (x, w, ro)
- `TOL = 1e-10`
- Orijinal dört karşılaştırmanın mantığı: ölçüm vektörü, parametre başına gradyan, readout gradyanı, dropped-omega

**Beklenen sıfır kümesinin dayanağı.** D-017 (Status: CONFIRMED) şunu söylüyor: "The final layer's RZ(ω) is exactly unobservable, in every CNOT variant". `rz_ry` mimarilerinde bu slot `apply_circuit` ve `ReferenceCircuit` tarafından hiç uygulanmıyor (kaynak kod doğrulandı). Yeni varsayım eklenmedi. Sıfır küme ayrıca referans implementasyonda da bağımsız olarak hesaplanıyor ve karşılaştırılıyor.

## 3. Çalıştırılan tam konfigürasyon matrisi

6 mimari (A_hist_default_ring, B_hist_range1_ring, C_corr_default_3p, D_corr_range1_3p, E_corr_default_2p, F_corr_range1_2p) × 4 ayar `(n, L) ∈ {(4,1), (4,2), (5,3), (6,2)}` = **24 konfigürasyon. Hiçbiri atlanmadı.**

Kontrol sayısı: 16 "full" konfigürasyon × 8 + 8 "rz_ry" konfigürasyon × 10 = **208**. Orijinal test, çalışabilseydi, 80 kontrol içerirdi; ek 128 kontrol yeni korumalardır.

**Sonuç (birincil, `lightning.qubit`):** koşum 1 ve koşum 2'nin ikisi de **exit 0, `208/208 checks passed`**, 24/24 konfigürasyon tamamen geçti.

## 4–6. Konfigürasyon başına sonuçlar (birincil koşum 1)

Sütunlar:
- `meas_err`: ölçüm vektörü max mutlak hata
- `max|J|`: `max|jac_pl|`
- `max|ΔJ|`: `max|jac_pl − jac_ref|`, tüm slotlar üzerinden
- `pp_err`: trainable parametreler üzerinden en kötü hata
- `ro_err`: readout gradyan hatası
- `minAct`: etkin gruplar arasında en küçük `max|.|`
- `deadω`: `rz_ry` mimarilerinde dropped-omega max|grad|
- `zeros`: sıfır grup sayısı ve PL ile referansın aynı olup olmadığı

| Konfigürasyon | Jacobian şekli | meas_err | max\|J\| | max\|ΔJ\| | pp_err | ro_err | minAct | deadω | zeros | Sonuç |
|---|---|---|---|---|---|---|---|---|---|---|
| A_hist_default_ring n=4 L=1 | (4,1,4,3) | 1.1e-16 | 0.699 | 5.6e-16 | 5.6e-16 | 6.7e-16 | 4.22e-03 | — | 4 = ref | PASS |
| A_hist_default_ring n=4 L=2 | (4,2,4,3) | 5.6e-16 | 0.497 | 7.2e-16 | 7.2e-16 | 7.8e-16 | 1.39e-02 | — | 4 = ref | PASS |
| A_hist_default_ring n=5 L=3 | (5,3,5,3) | 3.6e-16 | 0.455 | 5.2e-16 | 5.2e-16 | 5.0e-16 | 2.68e-03 | — | 5 = ref | PASS |
| A_hist_default_ring n=6 L=2 | (6,2,6,3) | 2.1e-16 | 0.326 | 3.3e-16 | 3.3e-16 | 6.1e-16 | 4.58e-03 | — | 6 = ref | PASS |
| B_hist_range1_ring n=4 L=1 | (4,1,4,3) | 1.1e-16 | 0.563 | 3.3e-16 | 3.3e-16 | 8.9e-16 | 3.24e-02 | — | 4 = ref | PASS |
| B_hist_range1_ring n=4 L=2 | (4,2,4,3) | 5.6e-16 | 0.421 | 5.3e-16 | 5.3e-16 | 8.9e-16 | 3.01e-02 | — | 4 = ref | PASS |
| B_hist_range1_ring n=5 L=3 | (5,3,5,3) | 2.2e-16 | 0.353 | 3.9e-16 | 3.9e-16 | 8.0e-16 | 4.47e-02 | — | 5 = ref | PASS |
| B_hist_range1_ring n=6 L=2 | (6,2,6,3) | 3.1e-16 | 0.301 | 3.2e-16 | 3.2e-16 | 4.4e-16 | 3.95e-02 | — | 6 = ref | PASS |
| C_corr_default_3p n=4 L=1 | (4,1,4,3) | 4.4e-16 | 0.790 | 5.6e-16 | 5.6e-16 | 5.6e-16 | 3.22e-02 | — | 4 = ref | PASS |
| C_corr_default_3p n=4 L=2 | (4,2,4,3) | 2.2e-16 | 0.835 | 3.9e-16 | 3.9e-16 | 4.3e-16 | 8.37e-03 | — | 4 = ref | PASS |
| C_corr_default_3p n=5 L=3 | (5,3,5,3) | 1.8e-16 | 0.479 | 3.3e-16 | 3.3e-16 | 3.7e-16 | 1.01e-02 | — | 5 = ref | PASS |
| C_corr_default_3p n=6 L=2 | (6,2,6,3) | 5.6e-16 | 0.323 | 4.4e-16 | 4.4e-16 | 6.7e-16 | 8.24e-03 | — | 6 = ref | PASS |
| D_corr_range1_3p n=4 L=1 | (4,1,4,3) | 2.8e-16 | 0.962 | 7.8e-16 | 7.8e-16 | 6.1e-16 | 2.69e-01 | — | 4 = ref | PASS |
| D_corr_range1_3p n=4 L=2 | (4,2,4,3) | 1.9e-16 | 0.393 | 4.6e-16 | 4.6e-16 | 5.6e-16 | 6.41e-03 | — | 4 = ref | PASS |
| D_corr_range1_3p n=5 L=3 | (5,3,5,3) | 3.9e-16 | 0.393 | 3.3e-16 | 3.3e-16 | 1.0e-15 | 5.98e-03 | — | 5 = ref | PASS |
| D_corr_range1_3p n=6 L=2 | (6,2,6,3) | 1.9e-16 | 0.795 | 5.6e-16 | 5.6e-16 | 7.5e-16 | 2.10e-03 | — | 6 = ref | PASS |
| E_corr_default_2p n=4 L=1 | (4,1,4,3) | 1.9e-16 | 0.909 | 3.3e-16 | 3.3e-16 | 4.4e-16 | 1.53e-01 | 0.0 | 4 = ref | PASS |
| E_corr_default_2p n=4 L=2 | (4,2,4,3) | 2.1e-16 | 0.884 | 6.7e-16 | 6.7e-16 | 1.3e-15 | 7.07e-03 | 0.0 | 4 = ref | PASS |
| E_corr_default_2p n=5 L=3 | (5,3,5,3) | 2.8e-16 | 0.256 | 4.2e-16 | 4.2e-16 | 1.0e-15 | 3.54e-03 | 0.0 | 5 = ref | PASS |
| E_corr_default_2p n=6 L=2 | (6,2,6,3) | 5.0e-16 | 0.580 | 5.0e-16 | 5.0e-16 | 5.0e-16 | 9.20e-03 | 0.0 | 6 = ref | PASS |
| F_corr_range1_2p n=4 L=1 | (4,1,4,3) | 7.1e-17 | 0.948 | 4.4e-16 | 4.4e-16 | 5.6e-16 | 9.78e-02 | 0.0 | 4 = ref | PASS |
| F_corr_range1_2p n=4 L=2 | (4,2,4,3) | 1.9e-16 | 0.469 | 4.6e-16 | 4.6e-16 | 6.7e-16 | 1.06e-03 | 0.0 | 4 = ref | PASS |
| F_corr_range1_2p n=5 L=3 | (5,3,5,3) | 3.9e-16 | 0.509 | 5.6e-16 | 5.6e-16 | 5.8e-16 | 6.29e-03 | 0.0 | 5 = ref | PASS |
| F_corr_range1_2p n=6 L=2 | (6,2,6,3) | 2.2e-16 | 0.720 | 5.0e-16 | 5.0e-16 | 8.1e-16 | 6.80e-04 | 0.0 | 6 = ref | PASS |

**Özet:**
- **Ölçüm parity (bölüm 4):** 24/24 PASS. En büyük hata 5.6e-16.
- **Jacobian parity (bölüm 5):** 24/24 PASS. Şekil, sonluluk ve sıfır-olmama korumaları geçti. En büyük `max|ΔJ|` 7.8e-16. En büyük readout hatası 1.3e-15. Toleransın yaklaşık 10⁵ kat altında.
- Gruplar düzeyinde tablo `results_run1.json` içinde, `group_max_abs_pl` alanında.

### 6. Dead-parameter kontrolü

- **rz_ry (E, F; 8 konfigürasyon):**
  - Önkoşul: Jacobian sıfır değil. `max|J|` 0.256 ile 0.948 arasında.
  - Dropped final ω için `max|grad|` = **0.0** (tam sıfır), 8/8 PASS.
  - Her trainable parametrenin gradyanı sıfır değil. En küçük grup değeri 6.80e-04 (`F n=6 L=2`), eşik 1e-10. 8/8 PASS.
  - Sonuç: inertness artık trivial biçimde geçmiyor.
  - Not: bu slot PennyLane modülünde hiç kullanılmadığı için tam sıfır beklenir. Kontrol, modülün o slotu gerçekten kullanmadığını doğrular.
- **Full Rot (A–D; 16 konfigürasyon):** Sıfır grup kümesi her konfigürasyonda tam olarak `{(L−1, q, 2) : q}` çıktı, yani n adet son katman ω'sı. Bu küme hem PennyLane'de hem NumPy referansında **aynı**. D-017 öngörüsüyle bağımsız olarak tutarlı. Bunun dışında sıfır grup yok, dolayısıyla incelenmesi gereken beklenmedik sıfır yok.

## 7. İkinci koşumun tekrarlanabilirliği

| Karşılaştırma | Sonuç |
|---|---|
| Birincil koşum 1 ile 2 (varsayılan iş parçacığı): exit kodu, 208/208, PASS/FAIL deseni, şekiller, sıfır gruplar, `n_checks` | **Aynı** |
| Birincil koşum 1 ile 2: bayt düzeyinde JSON veya stdout | **Aynı değil.** Hata büyüklükleri ULP düzeyinde farklı (örn. 7.22e-16 / 6.66e-16). Koşular arası `max|J|` farkı ≤ 1.1e-16. Her iki koşuda en büyük hata 1.33e-15. |
| Tanı (`diag/d023b_determinism.py`): aynı girdi (SHA `28fbadeb…`), tek süreç, 20 çağrı | `lightning.qubit`: **11 farklı** çıktı. `default.qubit`: 1. NumPy referansı deterministik. |
| Tanı: `OMP_NUM_THREADS=1` ile `lightning.qubit` | 20 çağrıda 1 farklı çıktı |
| Tamamlayıcı: tam matris `OMP_NUM_THREADS=1` ile iki kez | Her ikisi exit 0, 208/208. **JSON ve stdout bayt düzeyinde aynı.** |

**Yorum:** Koşular arası farkın kaynağı `lightning.qubit`'in çok iş parçacıklı (OpenMP) kayan nokta indirgeme sırasıdır. Girdiler, RNG ve referans deterministik. Tek iş parçacığında sonuçlar bit düzeyinde tekrarlanabilir. Fark, toleransın yaklaşık 10⁵ kat altında olduğu için PASS/FAIL sonucunu etkilemiyor.

Tamamlayıcı OMP=1 koşumları birincil sonuçların yerine geçmez. Ayrı dosyalarda tutuluyorlar: `supp_omp1_run*.{json,log}`.

## 8. Başarısızlıklar ve açıklamalar

Düzeltilmiş kopyada **başarısız kontrol yok** (208/208). Traceback yok.

Kayıt altına alınan ilgili başarısızlık: orijinal test (`scripts/test_pennylane_parity.py`), D-023A'da teşhis edilen koşum kodu hatası nedeniyle hâlâ exit 1 verir. Bu proje dosyası düzeltilmedi.

`default.qubit` üzerinde tam matris çalıştırılmadı. `lightning.qubit` üzerinde cihaz kaynaklı bir hata veya tutarsızlık görülmediği için talimat gereği gerekmedi. Yalnızca belirlenimsizlik tanısında tek konfigürasyonla kullanıldı.

## 9. SHA-256 ve ortam bütünlüğü

| Kontrol | Sonuç |
|---|---|
| `scripts/test_pennylane_parity.py` | `d39ae7ff…e746491`. Önce ve sonra aynı, manifestle aynı. |
| `src/quantum/pennylane_circuit.py` | `a0100fa8…528ece`. Önce ve sonra aynı. |
| `src/quantum/reference_circuit.py` | `e7ed9d64…75b4e2`. Önce ve sonra aynı. |
| Orijinal çıkarma (65 manifest girdisi) | 65/65 OK |
| `handoff_extract` ile `run_copy` farkı | Hâlâ yalnızca `reports/preflight.json` (ilk aşamadan) |
| Proje kopyalarına yeni dosya | Yok (`find -newer` boş) |
| `pip freeze` | Değişmedi |
| Repo `<main-project>` | `git status` temiz. Git işlemi yok. |

Yeni dosyaların tamamı scratchpad'de:
- `scratchpad/d023b/`: test kopyaları, diff, `run{1,2}.{log,exitcode}`, `results_run{1,2}.json`, `supp_omp1_run{1,2}.{log,json}`, `determinism_diag.log`, `summary_table.txt`, bu rapor
- `scratchpad/diag/d023b_determinism.py`
- `scratchpad/d023b_sha_before.txt`

## 10. D-023 için önerilen sınıflandırma: **PASS WITH CAVEATS**

**Gerekçe (PASS bileşeni):**
- Düzeltilmiş kopyada 24 konfigürasyonun tamamı ve 208 kontrolün tamamı 1e-10 toleransla geçti.
- Ölçüm vektörü, tüm Jacobian slotları, trainable parametreler ve readout gradyanında en büyük hata ≤ 1.3e-15.
- Jacobian'ların doğru şekilli, sonlu ve sıfır olmadığı her konfigürasyonda doğrulandı. D-023A'daki sessiz sıfır riski bu çalışmada dışlandı.
- Sıfır deseni PennyLane ile referans arasında birebir aynı ve D-017 ile tutarlı.
- İki birincil koşum PASS/FAIL ve yapı düzeyinde aynı. Tek iş parçacığında bayt düzeyinde aynı.

**Neden "WITH CAVEATS", neden düz PASS değil:**

1. **Kanıt orijinal testten değil, düzeltilmiş kopyadan.** Projenin kendi `scripts/test_pennylane_parity.py` dosyası hâlâ exit 1 veriyor. D-023'ün kapanması, orijinal testteki Jacobian satırının proje içinde düzeltilmesi (ayrı bir karar ve değişiklik) ya da bu kopyanın kanıt olarak resmen kabul edilmesine bağlı.
2. **Ortam, `environment.yml` ile birebir değil.** Python 3.11 + pip venv kullanıldı, conda değil. PennyLane 0.45.1, belgedeki `>=0.35` alt sınırından çok daha yeni. Sonuç bu sürüm kümesi için geçerli.
3. **Tek birincil cihaz.** Tam matris yalnızca `lightning.qubit` ile çalıştı. `default.qubit` ile parity ayrıca doğrulanmadı.
4. **`lightning.qubit` çok iş parçacığında bit düzeyinde deterministik değil.** Fark ULP düzeyinde ve sonucu etkilemiyor. Bit düzeyinde tekrarlanabilirlik için `OMP_NUM_THREADS=1` kaydedilmeli.
5. **Örnekleme kapsamı.** Her konfigürasyon için tek bir rastgele (x, w, ro) noktası test edildi, toplam 24 nokta. Bu, örneklenen noktalarda parity'dir, genel bir eşdeğerlik ispatı değildir. Ancak her iki implementasyon aynı kapı tanımlarından kurulduğu için bu genellikle yeterli kabul edilir.
6. **Aynı türev kuralı.** İki taraf da parameter-shift kullanıyor. Test, PennyLane'in parameter-shift uygulamasıyla NumPy'nin parameter-shift uygulamasını karşılaştırıyor, kuralın kendisini bağımsız olarak doğrulamıyor. Kuralın kendisi `test_numpy_sim.py` içinde sonlu farklarla ayrıca doğrulanmış.

**D-023 durumu bu raporla değiştirilmedi. OPEN kalıyor. Karar kullanıcı incelemesine bırakıldı.**
