> **Provenance.** Presentation copy for the archive repository. Source: scratchpad/d023c/D023C_REPORT.md (D-023C).
> Absolute session paths have been replaced with placeholders (`<venv>`, `<main-project>`); the
> original report in the session scratchpad is unmodified. Raw logs and diffs under `evidence/`
> are kept verbatim and still contain the original session paths.

# D-023C — Doğrulanmış Jacobian düzeltmesinin kanonik teste aktarılması

**Tarih:** 2026-12-02
**Kapsam:** Yalnızca `scripts/test_pennylane_parity.py` değiştirildi. Eğitim, ChEMBL, veri toplama, paket kurulumu ve Git işlemi yok. Karar belgeleri değişmedi.
**D-023 durumu:** OPEN. Bu rapor durumu değiştirmez.

**Kanonik proje kopyasının konumu:**
`scratchpad/run_copy/` bu oturumdaki çalışan proje köküdür. Değiştirilen dosya `scratchpad/run_copy/scripts/test_pennylane_parity.py`. Orijinal arşiv çıkarması `scratchpad/handoff_extract/` önceki talimatlar gereği değiştirilmedi ve referans olarak duruyor.

**Ortam:** Python 3.11.18, NumPy 2.4.6, SciPy 1.17.1, PennyLane 0.45.1, PennyLane-Lightning 0.45.0. venv `<venv>`. Cihaz `lightning.qubit`. Tolerans `1e-10`.

---

## 1. D-023B diff denetimi

| Kontrol | Sonuç |
|---|---|
| Kanonik test, değişiklik öncesi, ile `d023b/test_pennylane_parity_original_copy.py` | Byte düzeyinde aynı, SHA `d39ae7ff…` |
| Kanonik test, değişiklik öncesi, ile arşiv çıkarması | Byte düzeyinde aynı |
| `D023B_changes.diff` | `diff -u original_copy corrected` ile birebir yeniden üretiliyor |
| D-023B diff boyutu | 6 hunk, 99 değişmiş satır |

D-023B diff'indeki satırlar tek tek ayrıştırıldı.

**Aktarılan (bilimsel mantık):**
- `from pennylane import numpy as pnp`
- `wt = pnp.array(w, requires_grad=True)` ve `pnp.stack` ile Jacobian
- Şekil, sonluluk ve sıfır-olmama korumaları
- Tüm slotlar için referans Jacobian ve tam dizi karşılaştırması
- D-017 sıfır deseni kontrolü (PennyLane ve referans)
- Önkoşul başarısızlığında bağımlı kontrollerin FAIL / NOT EVALUABLE olarak yazılması
- `rz_ry` için "her trainable parametrenin gradyanı sıfırdan farklı" koruması
- Dead-omega kontrolünü açıklayan yorum

**Aktarılmayan (kopyaya özgü):**
- `argv[1]` proje kökü ve `argv[2]` JSON yolu: kanonik test `parents[1]` yol düzenini korudu.
- `json` importu, `records` / `rec` sözlükleri ve JSON yazımı
- "D-023B CORRECTED COPY" başlık satırı
- Konfigürasyon başına `    -> …` özet satırı ve `configurations:` satırı
- `n_before` / `all_pass` / `n_checks` kayıt kodu ve `group_max_abs_pl` / `min_active` tanı alanları

**Tek bilinçli uyarlama:** D-023B'de önkoşul başarısız olduğunda 4 bağımlı kontrol NOT EVALUABLE yazılıyordu. Kanonik testte `rz_ry` konfigürasyonları için 2 ek bağımlı kontrol de (dead-omega ve trainable non-zero) NOT EVALUABLE olarak yazılıyor. Böylece kontrol sayısı başarısızlık durumunda da 208 kalıyor ve hiçbir kontrol sessizce kaybolmuyor. Bölüm 9'daki negatif kontrol bunu doğruladı.

## 2. Kanonik teste aktarılan değişiklikler

Tam diff: `d023c/D023C_canonical_changes.diff`. 4 hunk, **+58 / −1 satır**. Orijinalden silinen tek satır hatalı Jacobian ifadesi:

```diff
-        jac_pl = np.array(qml.jacobian(lambda ww: np.array(qnode(x, ww)))(w))
+        # Trainable copy of the same weight values; the reference keeps `w`.
+        wt = pnp.array(w, requires_grad=True)
+        jac_pl = np.asarray(qml.jacobian(lambda ww: pnp.stack(qnode(x, ww)))(wt))
```

Diğer eklemeler:
- Docstring'e D-023C notu (11 satır)
- `pnp` importu
- Korumalar, referans Jacobian, tam dizi karşılaştırması ve D-017 sıfır deseni bloğu
- `rz_ry` trainable non-zero koruması ve açıklama yorumu

**Değişmeyenler:**
- `ARCHITECTURES`, `(n, L)` listesi, RNG tohumu 31337 ve çekiliş sırası (x, w, ro)
- `TOL = 1e-10`, BLOCKED / exit 77 dalı
- Orijinal dört karşılaştırmanın mantığı, check adları ve `w` ile yapılan referans hesapları

Sözdizimi doğrulandı (`ast.parse`).

## 3. Tam konfigürasyon ve kontrol sayısı

- 6 mimari × 4 `(n, L)` = **24 konfigürasyon**. Hiçbiri atlanmadı.
- Kontrol sayısı: 16 full-Rot × 8 + 8 `rz_ry` × 10 = **208**.

| Koşum (proje kökünden) | Exit | Sonuç |
|---|---|---|
| `<venv>/bin/python -I -B scripts/test_pennylane_parity.py` | **0** | **208/208 checks passed** |
| `OMP_NUM_THREADS=1 …` (koşum 1) | **0** | **208/208 checks passed** |
| `OMP_NUM_THREADS=1 …` (koşum 2) | **0** | **208/208 checks passed** |

Hiçbir koşumda FAIL, NOT EVALUABLE satırı, traceback veya uyarı yok.

Günlükler: `canonical_default.log`, `canonical_omp1_run1.log`, `canonical_omp1_run2.log` ve `.exitcode` dosyaları.

## 4. Ölçüm ve Jacobian parity sonuçları (varsayılan koşum)

- **Ölçüm vektörü:** 24/24 PASS.
- **Korumalar:** şekil 24/24, sonlu 24/24, `max|jac_pl| > 0` 24/24.
- **Tam dizi Jacobian karşılaştırması:** 24/24 PASS.
- **Parametre başına gradyanlar:** 24/24 PASS.
- **Readout gradyanı:** 24/24 PASS.
- **Hata büyüklüğü:** raporlanan en büyük hata 1.33e-15, toleransın yaklaşık 10⁵ kat altında.

Konfigürasyon başına değerler D-023B tablosuyla aynı mertebede. D-023B raporu bölüm 4–6'daki tablo geçerli, bkz. bölüm 7.

## 5. Dead-parameter ve sıfır grubu sonuçları

- **D-017 sıfır deseni:** 24/24 PASS. Her konfigürasyonda sıfır gruplar hem PennyLane'de hem referansta tam olarak `{(L−1, q, 2)}`. Ayrıntı metinleri D-023B ile birebir aynı.
- **Dropped final ω (`rz_ry`, 8 konfigürasyon):** 8/8 PASS, `max|grad| = 0.00e+00`.
- **Trainable non-zero koruması (`rz_ry`, 8 konfigürasyon):** 8/8 PASS. En küçük değer 6.796e-04 (`F_corr_range1_2p n=6 L=2`), D-023B ile aynı.
- Dead-omega kontrolü artık yalnızca sıfır olmadığı doğrulanmış bir Jacobian üzerinde çalışıyor. Bölüm 9'daki negatif kontrol, sessiz sıfır durumunda bu kontrolün PASS veremediğini gösteriyor.

## 6. `OMP_NUM_THREADS=1` tekrarlanabilirliği

- Koşum 1 ve koşum 2'nin günlükleri **byte düzeyinde aynı** (`cmp` farksız). İkisinde de exit 0 ve 208/208.
- Varsayılan (çok iş parçacıklı) koşumda hata değerleri, D-023B'de tespit edildiği gibi ULP düzeyinde değişebilir. Bunun kaynağı `lightning.qubit`'in OpenMP indirgeme sırası. PASS/FAIL sonucu etkilenmiyor.

## 7. D-023B ile karşılaştırma

| Soru | Sonuç |
|---|---|
| Konfigürasyon listesi aynı mı? | **Evet.** 24 konfigürasyon, aynı sıra. |
| Check adları ve PASS/FAIL kararları aynı mı? | **Evet.** 208 satırın hepsinde aynı (varsayılan koşum ile D-023B koşum 1). |
| Jacobian şekilleri aynı mı? | **Evet.** 24 şekil koruması metni birebir aynı. |
| Sıfır parametre grupları aynı mı? | **Evet.** 24 ayrıntı metni birebir aynı. |
| Dead-parameter sonuçları aynı mı? | **Evet.** 8/8 `0.00e+00`, trainable minimum 6.796e-04. |
| Hatalar aynı mertebede mi? | **Evet.** 96 hata metriği karşılaştırıldı. Kanonik (varsayılan) ile D-023B (koşum 1) arasındaki en büyük fark **8.3e-17**, yani ULP düzeyi. 81 satırda yalnızca son basamakta fark var. |
| `OMP_NUM_THREADS=1` altında | Kanonik test ile D-023B'nin `supp_omp1_run1.log` dosyasının 208 check satırı, başlık ve toplam satırı **byte düzeyinde aynı**. |

Sonuç: kanonik test, D-023B kopyasıyla **aynı bilimsel doğrulamayı** üretiyor. Tek iş parçacığında sayısal olarak bitwise aynı.

## 8. SHA-256 ve ortam bütünlüğü

| Dosya | Önce | Sonra | Durum |
|---|---|---|---|
| `scripts/test_pennylane_parity.py` | `d39ae7ff…e746491` | `09f2436f…1c9536a2dad` | **Beklenen değişiklik** |
| `src/quantum/pennylane_circuit.py` | `a0100fa8…528ece` | `a0100fa8…528ece` | Değişmedi |
| `src/quantum/reference_circuit.py` | `e7ed9d64…75b4e2` | `e7ed9d64…75b4e2` | Değişmedi |

Diğer bütünlük kontrolleri:

| Kontrol | Sonuç |
|---|---|
| `pip freeze` | Değişmedi |
| D-023B kopyası ve diff | SHA değişmedi (`bca6043f…`, `4e4ba156…`) |
| Arşiv çıkarması (65 manifest girdisi) | 65/65 OK, dokunulmadı |
| `run_copy` ile arşiv farkı | `reports/preflight.json` (ilk aşamadan) ve `scripts/test_pennylane_parity.py` (bu aşama). Başka fark yok. |
| `run_copy` içinde değişiklik sonrası yeni veya değişmiş dosya | Yalnızca `scripts/test_pennylane_parity.py` |
| Repo `<main-project>` | `git status` temiz, Git işlemi yok |
| `environment.yml`, diğer testler, karar belgeleri | Dokunulmadı |

## 9. Başarısızlıklar, negatif kontrol ve sınırlamalar

**Kanonik testte başarısızlık yok.**

**Negatif kontrol** (yalnızca scratchpad, `d023c/negative_control/`): Kanonik testin iki kopyasında yalnızca Jacobian satırı eski hatalı biçime geri döndürüldü. Kopyaların proje köküne `sys.path` ile bakması için tek bir yol satırı da değiştirildi. Proje dosyasına dokunulmadı.

| Kopya | Hata türü | Exit | Sonuç |
|---|---|---|---|
| `nc1_empty_jacobian` | D-023A'daki orijinal hata: düz `w` ve `np.array` | **1** | 24/208. Yalnızca 24 ölçüm kontrolü geçti. 72 koruma FAIL. Bağımlı 112 kontrol NOT EVALUABLE ve FAIL. |
| `nc2_silent_zero` | Sessiz sıfır: trainable `w` ve `np.array` | **1** | 72/208. Ölçüm, şekil ve sonluluk geçti. 24 `max\|jac_pl\| > 0` koruması FAIL. Dead-omega dahil 112 bağımlı kontrol NOT EVALUABLE. |

Bu sonuçlar şunları gösteriyor:
1. Korumalar D-023A'daki her iki hata türünü de yakalıyor.
2. Sessiz sıfır durumunda eski dead-omega kontrolü artık trivial biçimde PASS veremiyor.
3. Önkoşul başarısızlığında kontrol sayısı 208'de kalıyor. Hiçbir kontrol atlanmıyor.

**Sınırlamalar:**
1. Ortam `environment.yml` ile birebir değil: conda yerine pip venv kullanıldı. PennyLane 0.45.1, belgedeki `>=0.35` alt sınırından çok daha yeni. Sonuç bu sürüm kümesi için geçerli.
2. Tam matris yalnızca `lightning.qubit` üzerinde çalıştı. `default.qubit` ile ayrıca doğrulanmadı.
3. `lightning.qubit` çok iş parçacığında byte düzeyinde deterministik değil (ULP). Bitwise tekrar için `OMP_NUM_THREADS=1` gerekiyor.
4. Her konfigürasyonda tek rastgele (x, w, ro) noktası, toplam 24 nokta. Bu örneklenen noktalarda parity'dir, genel eşdeğerlik ispatı değildir.
5. İki taraf da parameter-shift kullanıyor. Kuralın kendisi `test_numpy_sim.py` içinde sonlu farklarla ayrıca doğrulanmış.
6. Değişiklik yalnızca oturumun çalışma kopyasında (`run_copy`). Kullanıcının yerel proje kopyasına ve arşive aktarılmadı. Git geçmişi olmadığı için değişiklik bir commit ile kayıt altında değil. Kayıt `D023C_canonical_changes.diff` dosyasında.
7. Değişiklik bir test dosyasında yapıldı. `docs/SCIENTIFIC_DECISIONS.md` ve `RESEARCH_LOG.md` güncellenmedi. D-023B ve D-023C bulgularının (harness hatası, düzeltme, OMP belirlenimsizliği) proje belgelerine işlenmesi ayrı bir karar.

## 10. D-023 için önerilen nihai sınıflandırma: **PASS WITH CAVEATS**

**PASS gerekçesi:**
- Projenin kendi kanonik testi artık **exit 0 ve 208/208** veriyor. 24 konfigürasyonun hepsi ölçüm, tam Jacobian, parametre başına gradyan, readout gradyanı, D-017 sıfır deseni ve dead-parameter kontrollerinde 1e-10 toleransla geçti. En büyük hata 1.33e-15.
- D-023B'de "kanıt yalnızca kopyadan" şeklindeki ilk çekince **giderildi**. Kanonik test aynı sonucu veriyor ve tek iş parçacığında D-023B ile bitwise aynı.
- Korumaların gerçek hataları yakaladığı negatif kontrolle gösterildi.

**Neden düz PASS değil:** Bölüm 9'daki sınırlamalar 1–4 hâlâ geçerli. Özellikle tek cihaz, `environment.yml`'den farklı ortam ve sürüm seti, ve D-023 bulgularının karar belgelerine henüz işlenmemiş olması.

**Önerilen sonraki adımlar** (her biri onayınıza bağlı):
1. `default.qubit` ile tam matrisin ayrı bir doğrulama koşumu (yaklaşık 6 saniye).
2. Kullanılan ortamın bir lock dosyasına kaydedilmesi (`pip freeze` kaydı zaten scratchpad'de) ve `OMP_NUM_THREADS=1` notunun eklenmesi.
3. D-023 kararının sizin incelemenizden sonra `SCIENTIFIC_DECISIONS.md` ve `RESEARCH_LOG.md` dosyalarına işlenmesi.

**D-023 durumu, karar belgeleri ve diğer gate'ler (D-005 dahil) değiştirilmedi.**
