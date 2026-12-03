# Data feasibility report — Phase 1

**Date:** 2026-12-01
**Verdict: NOT ASSESSED — retrieval was blocked by the execution environment.**

This report exists to state that plainly. It contains no dataset size, no
ChEMBL target ID and no record count, because none were obtained.

---

## 1. What was blocked, and how it was determined

| Resource | Needed for | Result |
|---|---|---|
| `www.ebi.ac.uk` (ChEMBL REST API) | Phase 1 retrieval | **HTTP 403** `connect_rejected` from the egress proxy |
| `pypi.org` | installing RDKit / PyTorch / PennyLane | **DNS resolution failed** |

The ChEMBL refusal is a policy decision, not a transient fault: the proxy
answered 403 on `CONNECT`, and the proxy's own documentation states that a
refusal means the host is not on this session's allow-list. It was therefore
not retried or routed around.

Reproduce the finding: `python3 scripts/00_preflight.py`
Machine-readable record: `reports/preflight.json`

### Available vs. missing dependencies

| Present | Missing (blocks) |
|---|---|
| numpy 2.5.3, pandas 3.0.5, scikit-learn 1.9.1, scipy 1.18.1, matplotlib 3.11.2, requests 2.34.2 | **rdkit** (Phases 2, 3, 4), **torch** (5-7), **pennylane** (6), lightgbm/xgboost (5), qiskit (11), selfies (12) |

Compute available: 2 CPU cores, 7 GiB RAM, 30 GiB free disk, no GPU. This is
sufficient for the whole project as scoped — a 4-10 qubit statevector
simulation is not GPU-bound and the classical bottleneck is small.

---

## 2. What this does *not* mean

It does not mean the data are unavailable. It means **this session could not
check.** The distinction matters: the feasibility question (D-005) is still
open, not answered negatively.

Specifically, the following remain unknown and must not be asserted anywhere:

- the correct ChEMBL target ID for KPC-2 or NDM-1;
- how many IC50 or Ki records either target has;
- how many survive the filter chain;
- how many unique compounds remain after standardization and deduplication;
- whether the measurements come from comparable assay series;
- whether the 300-compound threshold is met.

---

## 3. What was built instead

The Phase 1 pipeline is written, reviewable and ready to run. It is
unexecuted.

| Component | Purpose | State |
|---|---|---|
| `src/chembl/client.py` | Provenance-recording REST client: immutable timestamped raw files, pagination, ChEMBL release capture, retries on transient status codes, hard failure on policy refusals | written, unrun |
| `scripts/01_discover_targets.py` | Searches 8 terms, writes every candidate with organism and UniProt accession to CSV, **refuses to auto-select**, emits a template for human sign-off | written, unrun |
| `scripts/02_fetch_activities.py` | Probes the live activity + assay schema and records observed field names **before** any filtering; retrieves IC50 and Ki into separate files | written, unrun |
| `src/preprocess/filters.py` | Audited filter chain; cannot apply a filter without logging before/removed/after/reason | written, **tested (20/20)** |
| `src/preprocess/standardize.py` | RDKit standardization preserving stereochemistry and provenance; duplicate aggregation that flags rather than drops; Bemis-Murcko scaffold folds | written, scaffold splitter **tested** |

Two components were validated without network or RDKit:

- **Filter chain** — 20/20 checks on synthetic fixtures designed so each row
  is removed by exactly one filter. Unit conversion, pX arithmetic, audit-trail
  arithmetic and chaining all verified, plus the requirement that a missing
  confidence field is *recorded as skipped* rather than silently ignored.
- **Scaffold splitter** — verified that no scaffold spans two folds, folds are
  balanced (30/25/24/24/24 on a synthetic distribution), every index appears
  exactly once, and the result is deterministic.

---

## 4. The one phase that did execute

Phase 8's gradient diagnostics need no dataset, so they were run in full:
80 conditions, 16 000 exact parameter-shift gradient evaluations.

Headline results — see `reports/gradient_diagnostics.md`:

1. **A structurally untrainable parameter was found in the proposed
   architecture.** At depth 1 with a local readout, the layer-0 qubit-0
   parameters have exactly zero gradient (~1e-32), because a full CNOT ring
   turns `⟨Z₀⟩` into `Z₁…Z_{n−1}`, which has no support on qubit 0. Verified
   three ways and fixed by omitting the final layer's entangling gates.
2. **The local-observable barren-plateau mitigation does not apply to this
   ansatz** (local/global variance ratios 0.3-1.3x, identical decay rates).
3. **Gradient variance decays ~2^−n already at 4-10 qubits**; depth saturates
   past 2-4 layers.
4. **Small-angle initialization raises initial gradient variance 2-35x.**

Finding 1 is an architecture bug caught before any data was collected.

---

## 5. Required actions, in order

1. **Unblock ChEMBL.** Allow `www.ebi.ac.uk` for the session (claude.ai →
   Settings → Capabilities on an individual plan; Organization settings →
   Capabilities for Team/Enterprise). Alternatively run scripts 01-03 on a
   local machine.
2. **Build the environment** from `environment.yml` (conda-forge; RDKit is not
   reliably pip-installable). Confirm with `scripts/00_preflight.py`.
3. **Run `01_discover_targets.py`.** Verify each candidate's UniProt accession
   on uniprot.org by hand. Fill in `config/targets_confirmed.json`. Nothing
   downstream runs without it, by design.
4. **Run `02_fetch_activities.py --endpoint IC50 --probe-only`** and read
   `reports/activity_schema_IC50.json`. Note which confidence field actually
   exists before enabling that filter.
5. **Retrieve IC50, then Ki separately.** Commit the raw JSON and provenance
   sidecars.
6. **Apply the filter chain and report the audit table.** The table, not the
   final count alone, is what makes the dataset defensible.
7. **Apply the D-005 decision rule** to the resulting unique-compound count
   and record the outcome in `docs/RESEARCH_LOG.md`.

Until step 7, Phases 3 and later remain blocked, and the primary research
question stays as stated. It must not be quietly rewritten to fit whatever
data turns up.
