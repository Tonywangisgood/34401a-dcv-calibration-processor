# Offline Calibration Data Processing, Measurement Uncertainty Evaluation & Conformity Assessment Tool

An offline Python tool for DC voltage (DCV) calibration data processing, measurement uncertainty evaluation, and conformity assessment of a **Keysight / Agilent 34401A (6½-digit DMM)** calibrated against a **Fluke 5720A Series II** multifunction calibrator. It uses only the Python 3.8+ standard library with no external dependencies.

- Version: `v1.0.0` (not yet bench-validated, pending laboratory validation; see Section 8)
- Main script: `dcv_calibration_processor.py`
- Point plan: `CG15_v3_plus_Keysight_34401A_5Zero_31Gain`
- License: GNU GPL v3.0 or later (see [`LICENSE`](LICENSE))

Key technical features:
- Triangular quantization model for Keysight 34401A Math Null readings, reusing same-range copper-short zero verification data for single-reading null noise without extra bench measurements.
- Three-regime zero/null noise model: still zero, adjacent-code boundary jumping ($d/2$ Type B upper bound when noise $\ll d$), and multi-code noise, plus a gain-point single-reading std floor $s$ merged with $u_A$ at $\nu = n - 1$. Monte Carlo coverage verification across 42 noise/pattern cells is archived in [`validation/null_model_mc_coverage.csv`](validation/null_model_mc_coverage.csv) and can be regenerated with `python validation/mc_null_model.py`.
- Smooth full-domain 95.45% coverage factor $k$ via continuous Student-$t$ + rectangular/triangular convolution, avoiding step discontinuities at fixed ratio cutoffs.
- Exact `Decimal` tolerance calculation from nominal values and ILAC-G8 conformity evaluation on reported rounded values for straightforward hand verification.
- Built-in ISO/IEC 17025 compliance checks (pre-use standard verification, temperature window, Front/Rear terminal consistency, zero closure, and overwrite protection).

Primary references:
- Keysight 34401A Service Guide, Edition 9 (August 2014)
- Fluke 5700A/5720A Series II Extended Specifications (2012)
- JCGM 100:2008 (GUM) and EA-4/02 M:2013
- EURAMET cg-15 Version 3.0 (02/2015)
- ILAC-G8:09/2019 and ISO/IEC 17025:2017

---

## 1. Scope, Reference Standard Policy & Environmental Window

### 1.1 Specification Basis
Routine periodic calibration uses the DUT's 1-Year specifications (EURAMET cg-15 v3.0 §4.3; 4:1 TUR per §4.4). New-instrument acceptance uses 90-Day specifications directly (Keysight 34401A Service Guide p. 66). 24-Hour specifications apply only to short-term measurements within 23 °C ± 1 °C right after adjustment and are not used for routine calibration unless specifically requested.

### 1.2 Uncorrected Reference Standard Use (`SPEC_NOMINAL`)
When periodic calibration confirms the Fluke 5720A operates within manufacturer specifications, it is used uncorrected (`ref_actual_v = nominal_v`). Output bias, drift, and linearity errors are accounted for through the 5720A 1-Year 95% Absolute Specifications.

- Pre-use conformity check (ISO/IEC 17025 §6.4.4): `run_metadata.json` must set `reference_standard.spec_conformity_confirmed = true` and provide a non-empty `reference_standard.spec_conformity_record_id`; otherwise execution stops with exit code `10`.
- Nominal value check: Under `SPEC_NOMINAL`, blank `ref_actual_v` fields default to `nominal_v`; non-matching values raise a validation error.
- Certificate correction mode: `CERT_ACTUAL` and `CERT_PLUS_DRIFT` are not yet validated and are disabled in this release. The underlying `TL(nominal_v, range)` and `E(mean_reading, ref_actual_v)` interfaces remain decoupled for future validated extension to DC voltage artifact standards (e.g., Fluke 732B).

### 1.3 No-TC Temperature Window
The tolerance and uncertainty models omit temperature-coefficient terms and require all three conditions simultaneously:

1. Reference standard calibration temperature (`std_tcal_c`) within `19.0–24.0 °C` (tightened from the Fluke 5720A `15–35 °C` specification as an internal laboratory policy).
2. Laboratory calibration temperature (`lab_temp_c`): `18.0–28.0 °C` for 1-Year / 90-Day modes, or `22.0–24.0 °C` when `force_24h_spec = true`.
3. Temperature difference `|lab_temp_c - std_tcal_c| <= 5.0 °C`.

Any excursion sets `OUT_OF_CONTROL_WINDOW`, returns `Not Evaluable (Temp Out of Window)` for conformity, and sets the adjustment advisory to `N/A (Temp Out of Window)`.

---

## 2. Quick Start & CLI Exit Codes

The repository's `sample_data/` folder contains simulated example files so you can test the production CLI immediately. Replace them with your own measurement files for real calibrations.

```bash
# 1. Run built-in unit tests (9 tests)
python dcv_calibration_processor.py --self-test

# 2. Generate simulated data in demo_data/ and run the 36-point workflow (5 zeros + 31 gain)
python dcv_calibration_processor.py --demo --out demo_out

# 3. Run on sample_data/ or your own measurement files (refuses to overwrite existing reports)
python dcv_calibration_processor.py \
  --meta sample_data/run_metadata.json \
  --readings sample_data/raw_readings.csv \
  --zeros sample_data/zero_verification.csv \
  --out output_reports

# Pass --force to overwrite existing demo data or report files
python dcv_calibration_processor.py --demo --out demo_out --force
```

| Exit Code | Meaning |
|---|---|
| `0` | Success (or all `--self-test` cases passed) |
| `1` | One or more `--self-test` cases failed |
| `2` | Command-line syntax error (`argparse`) |
| `3` | Input file not found (`FileNotFoundError`) |
| `4` | Metadata JSON syntax error (with line and column) |
| `5` | Insufficient file or directory permissions (`PermissionError`) |
| `6` | Other runtime error (`ValueError / OSError`) |
| `10` | Data or compliance validation error (`ValidationError`) |

---

## 3. Point Plan, Zero Closure & 5720A Range Mapping

### 3.1 Point Selection Basis (EURAMET cg-15 v3.0 §3.4.1.1)
The built-in calibration point plan follows EURAMET cg-15 v3.0 §3.4.1.1 and Table 2, incorporating the verification points specified in the Keysight 34401A Service Guide (pp. 68–69) to form a baseline DCV point set for a 6½-digit DMM.

The default 36-point plan (5 zero points + 31 gain points) does not include customer-specific custom test points. Additional points can be included directly in `raw_readings.csv`; they are evaluated alongside the default plan, whose completeness check only requires the default points to be present. `allow_partial_plan: true` is needed only when default points are omitted. Changing the default plan itself (e.g., `build_32pt_dcv_plan()`) is a code modification and requires re-validation per Section 8.

### 3.2 Operating Modes & Zero / Terminal Constraints
- Full mode (recommended, with `--zeros`): `zero_verification.csv` (5-range copper-short zeros, Math Null OFF) + `raw_readings.csv` (31 non-zero gain points, Math Null ON) = 36 unique points.
- Standalone mode (without `--zeros`): `raw_readings.csv` containing the 100 mV copper-short zero and 31 non-zero gain points = 32 unique points.

Constraints:
1. Any `DCV_GAIN` point with `math_null_applied = True` requires a raw zero offset verification (`ZERO_SHORT`, Math Null OFF) on the same range. Running standalone mode without `--zeros` therefore requires `require_math_null_for_dcv = false` and `math_null_applied = False` on the 1 V–1000 V gain points.
2. The 34401A stores Front and Rear zero calibration constants separately (Service Guide pp. 67, 77). `dut_info.terminal` is mandatory (`"Front"` or `"Rear"`). When a CSV includes a `terminal` column, every row across both files must match `dut_info.terminal`.
3. Duplicate `ZERO_SHORT` ranges across `--zeros` and `raw_readings.csv` are rejected.

| 34401A Range | 6½-Digit Step $d$ | Calibration Points | Active 5720A Range | 5720A 1-Yr 95% Spec | Hardware & Check Notes |
|---|---|---|---|---|---|
| 5-Range Zeros | Per range | 100 mV–1000 V short (5 pts) | 4-Wire Copper Short | — | Math Null OFF; 1-Yr limits ±3.5 µV / ±7 µV / ±50 µV / ±600 µV / ±10 mV |
| 100 mV | `0.1 µV` | `+10, +50, +90, +100, -90 mV` *(+0 mV standalone)* | 220 mV | `7.5 ppm + 0.4 µV` | Set `>10 GΩ` (avoids `5 ppm` loading error from 5720A `50 Ω` output) |
| 1 V | `1 µV` | `+0.1 V` | 220 mV (cross-range) | `7.5 ppm + 0.4 µV` | Set `>10 GΩ` |
| 1 V | `1 µV` | `+0.5, +0.9, +1, -0.9 V` | 2.2 V | `5.0 ppm + 0.7 µV` | Set `>10 GΩ` |
| 10 V | `10 µV` | `±1 V` | 2.2 V (cross-range) | `5.0 ppm + 0.7 µV` | Set `>10 GΩ` |
| 10 V | `10 µV` | `+3, ±5, ±7, ±9, ±10 V` | 11 V | `3.5 ppm + 2.5 µV` | Mid-range linearity check |
| 100 V | `100 µV` | `+10 V` | 11 V (cross-range) | `3.5 ppm + 2.5 µV` | Fixed `10 MΩ`; triangular `ratio ≈ 2.13` under Math Null |
| 100 V | `100 µV` | `+50, +90, +100, -90 V` | 220 V | `5.0 ppm + 40 µV` | Fixed `10 MΩ` |
| 1000 V | `1 mV` | `+100 V` | 220 V (cross-range) | `5.0 ppm + 40 µV` | Fixed `10 MΩ`; prefers 220 V range |
| 1000 V | `1 mV` | `+500, +900, +1000, -900 V` | 1100 V | `6.5 ppm + 400 µV` | No 20% overrange ($\le 1000\,\text{V}$); settle $\ge 5\,\text{s}$ |

---

## 4. Bench Setup & Procedure

### 4.1 Instrument Pre-Checks
- Environment: `19.0 <= std_tcal_c <= 24.0 °C`, `18.0 <= lab_temp_c <= 28.0 °C` (`22.0–24.0 °C` for 24h), `|lab_temp_c - std_tcal_c| <= 5.0 °C`, RH in `[0, 80)%`.
- 34401A setup: warm-up $\ge 2\,\text{h}$ (min $1\,\text{h}$), manual range, 6½ digits, `10 NPLC` or `100 NPLC`, `Autozero = ON`, explicit `dut_info.terminal` (`Front` or `Rear`; calibrate separately if testing both terminals).
- High-Z impedance: after power-on/reset the 34401A defaults to `10 MΩ`. Set `Shift + <` → `A: MEAS MENU` → `3: INPUT R` → `AUTO` (or SCPI `INP:IMP:AUTO ON`) so `100 mV / 1 V / 10 V` use `>10 GΩ`.
- 5720A status: pre-use spec conformity confirmed with record ID; `cert_cal_date <= calibration_date <= cert_due_date` and calibration age $\le 366$ days; DC Zeros age $\le 30$ days.

### 4.2 Three-Phase Sequence
Per EURAMET cg-15 §3.4.2.1, `Math Null` is performed per range on a low-thermal-EMF 4-wire copper short (not on the calibrator `0 V` output). Residual thermal EMF after switching leads to the 5720A is budgeted in `u_emf`, and single-reading null quantization/noise is budgeted in `u_null`.

1. As-Found: connect the 4-wire copper short (~5 min thermal settling); record 5-range raw zeros with Math Null OFF ($n_0 \ge 10$ each) into `zero_verification.csv`; apply Math Null per range and log reference values; switch to the 5720A and measure the 31 gain points into `raw_readings.csv`.
2. Adjustment (conditional): while Keysight Service Guide p. 61 recommends re-adjustment every cycle, this workflow follows EURAMET cg-15 §3.3.4 and recommends adjustment when As-Found produces `Fail` / `Conditional Fail` or exceeds 50% of the 1-Year specification (Service Guide pp. 77–78).
3. As-Left: repeat 5-range raw zero verification (Math Null OFF), then repeat Math Null and gain verification.

---

## 5. Measurement Uncertainty Model

### Measurement Equations
- Gain point (`DCV_GAIN`, Math Null ON): $E_x = \overline{V}_{\text{DUT}} - V_{\text{ref,actual}} + \delta V_{\text{res}} - \delta V_{\text{null}} - \delta V_{\text{ref}} + \delta V_{\text{emf}}$
- Copper-short zero (`ZERO_SHORT`, Math Null OFF): $E_0 = \overline{V}_{\text{DUT},0} + \delta V_{\text{res}} + \delta V_{\text{emf}}$

### Step 1: Standard Uncertainties & RSS Combination
- Type A repeatability: default $n \ge 10$ per point (EA-4/02 §5.3; `allow_low_n: true` allows $2 \le n < 10$). $u_A = s / \sqrt{n}$, $\nu_A = n - 1$; identical readings give $s = 0, u_A = 0$.
- Reading resolution: $u_{\text{res}} = d / (2\sqrt{3})$, rectangular, $\nu = \infty$.
- Math Null component (included when `math_null_applied = True`):
  $$u_{\text{null}} = \sqrt{u_{\text{res}}^2 + u_{\text{null,noise}}^2}$$
  - Quantization: $u_{\text{null,res}} = u_{\text{res}} = d / (2\sqrt{3})$; reading minus null quantization forms symmetric $\text{Triangular}(-d, d)$ with combined standard uncertainty $\sqrt{2}\,u_{\text{res}} = d / \sqrt{6}$.
  - Zero jumping and single-reading noise $u_{\text{null,noise}}$ (from same-range `ZERO_SHORT` data):
    - `span == 0` (still zero): `u_null_noise = 0` ($u_{\text{null}} = d / \sqrt{12}$);
    - `0 < span <= d` (adjacent-code jumping, where true zero sits near a code boundary and single-reading null error is bimodal near $\pm d/2$): sets Type B upper bound $u_{\text{null,noise}} = d / \sqrt{6}$ (excluded from Welch-Satterthwaite DOF), giving $u_{\text{null}} = \sqrt{d^2/12 + d^2/6} = d/2$ (valid when noise is much smaller than $d$, independent of split ratio), logged as `INFO_NULL_ADJACENT_CODE(span=...d,u_null=d/2_TypeB)`;
    - `span > d` (multi-code spread): includes Type A single-reading std $u_{\text{null,noise}} = s_0$ with $\nu_0 = n_0 - 1$;
    - Mid-noise floor: when DUT noise is comparable to $d$ ($\approx 0.3\,d\text{–}0.8\,d$), 10 zero readings may still appear still or adjacent-code. The gain point's single-reading std $s$ is therefore applied as a floor: $u_{\text{null,noise}} = \max(u_{\text{null,noise}},\, s)$. When $s$ dominates, it comes from the same $n$ readings as $u_A$, carries $\nu = n - 1$, merges with $u_A$ in the DOF denominator (Step 3), and logs `INFO_NULL_NOISE_GAIN_FLOOR(s=...d,TypeA_nu=n-1)`.
- Reference standard (Fluke 5720A): `SPEC_NOMINAL` only (alias `5720A_SPEC_95`), 1-Year 95% Absolute Spec divided by $k = 1.96$ ($\nu = \infty$).
- Connection thermal EMF (zero and gain points): $u_{\text{emf}} = a_{\text{emf}} / \sqrt{3}$ (default half-width `0.2 µV`).
- Combined standard uncertainty:
  $$u_c = \sqrt{u_{\text{ref}}^2 + u_A^2 + u_{\text{res}}^2 + u_{\text{null,res}}^2 + u_{\text{null,noise}}^2 + u_{\text{emf}}^2}$$

### Step 2: Quality Flags & JJF 1587-2016 Comparison
1. Stability flag (`WARN_STABILITY`): raised when $u_A > u_{\text{res}}$ ($s > 0.913\,d$ at $n = 10$).
2. Overlap review flag (`WARN_OVERLAP_REVIEW`): compares RSS vs. Max combination of $(u_A, u_{\text{res}})$ on total $u_c$; flags when $\Delta_{\text{overlap}} \ge 5\%$ (anchored to 2-significant-digit rounding tolerance, $0.05 / 1.0 = 5\%$).

> Reference comparison with Chinese specification JJF 1587-2016: In China's national metrology specification JJF 1587-2016 (*Calibration Specification for Multimeters*, 数字多用表校准规范), the worked uncertainty example in Appendix A (A.4, combined standard uncertainty) states: *"Considering the overlap between repeatability and resolution of the digital multimeter under test, the smaller of the two is discarded when combining standard uncertainties"* (original text: “考虑到被测数字表读数的重复性和分辨力存在重复，在合成标准不确定度时将二者中较小值舍去”). This is noted for reference only; the method implemented here (retaining both $u_A$ and $u_{\text{res}}$ in RSS with a 5% review flag, plus triangular quantization and noise-floor modeling for Math Null) differs substantially from that example.

### Step 3: Continuous Effective Degrees of Freedom
- Non-quantization combination: $u_{\text{other}} = \sqrt{u_{\text{ref}}^2 + u_A^2 + u_{\text{null,noise}}^2 + u_{\text{emf}}^2}$
- Continuous Welch-Satterthwaite DOF (interpolated per GUM G.4.1 Note 1; note EA-4/02 E2(c) truncates downward, which is slightly more conservative only at very low $\nu$). Type B $d/\sqrt{6}$ has $\nu = \infty$. When the gain floor $s$ dominates, $s$ and $u_A$ share the same $n$ readings (relative std $\approx [2(n-1)]^{-1/2}$, ~24% at $n = 10$, GUM E.4.3 / Table E.1), carry $\nu = n - 1$ (GUM G.4.2 Eq. (G.3)), and merge into one correlated term $(u_A^2 + s^2)^2 / (n - 1)$:
  $$\nu_{\text{eff}} = \frac{u_c^4}{D_\nu}, \qquad \nu_{\text{other}} = \frac{u_{\text{other}}^4}{D_\nu}$$
  where $D_\nu = \dfrac{(u_A^2 + s^2)^2}{n - 1}$ when the gain floor dominates, and $D_\nu = \dfrac{u_A^4}{n - 1} + \mathbb{I}_{\text{TypeA}}\dfrac{u_{\text{null,noise}}^4}{n_0 - 1}$ otherwise.

### Step 4: Full-Domain 95.45% Continuous Convolution Coverage Factor $k$
Across all `quant_ratio ∈ [0, ∞)`, $k$ is solved smoothly at $p = 95.45\%$:

| Quantization Shape | Condition | Continuous Convolution Model ($p = 95.45\%$) | Asymptotic Limits |
|---|---|---|---|
| Single (`Rectangular`) | `ZERO_SHORT` or Math Null OFF | Student-$t(\nu_{\text{other}})$ + $\text{Uniform}(-d/2, d/2)$ analytical integral | `ratio → 0`: $t_{95.45}(\nu)$ (`2.00`); `ratio → ∞`: `1.6532` (`1.65`) |
| Dual (`Triangular`) | `DCV_GAIN` with Math Null ON | Student-$t(\nu_{\text{other}})$ + $\text{Triangular}(-d, d)$ piecewise 12-pt Gauss-Legendre | `ratio → 0`: $t_{95.45}(\nu)$ (`2.00`); `ratio → ∞`: `1.9270` (`1.93`) |

When `quant_ratio >= 1.5`, `INFO_QUANT_SIGNIFICANT(shape, ratio, k)` is logged (cf. cg-15 §5.2.3.4).

#### Rounding & Reproducibility (GUM §7.2.6)
1. Tolerance limit `TL` is computed from `nominal_v` in exact `Decimal` (Keysight Service Guide p. 69), matching the printed value across all 36 points.
2. Expanded uncertainty `U_rep` is rounded up (`ROUND_CEILING`) to 2 significant digits.
3. Indication error `E_rep` is rounded (`ROUND_HALF_UP`) to match the decimal place of `U_rep`.
4. TUR and ILAC-G8 comparisons run in exact `Decimal` on printed `E_rep`, `U_rep`, and `TL`. Note: because conformity uses rounded `E_rep`, a raw `|E|` exceeding `AL` by less than half a least-significant digit of `U_rep` (up to ~5% $U$) may round to `Pass`; with ceiling rounding on `U_rep`, overall risk is typically conservative (except when raw $U$ lands exactly on two significant digits). Raw unrounded values are preserved in CSV/JSON.

---

## 6. Specification Basis & Conformity Assessment

### 6.1 Specification Selection
- `force_24h_spec = true` → 24-Hour (`lab` `22.0–24.0 °C`, `t_cal` `19.0–24.0 °C`, `|ΔT| <= 5 °C`).
- `is_new_acceptance = true` → 90-Day (new-unit acceptance).
- `use_90d_spec = true` (non-new customer agreement) → 90-Day (logs audit warning).
- Default (routine As-Found / As-Left) → 1-Year.

### 6.2 ILAC-G8 Decision Rules
`decision_rule` requires `rule_id`, `risk_type` (`"specific"` or `"global"`), `statistical_assumption`, and `agreed_with_customer == true` whenever `rule_id != "NONE"`:

- `NONE`: no conformity statement (`Not Requested`).
- `SIMPLE_ACCEPTANCE` (`specific`): $w = 0, AL = TL$. Checks $|E_{\text{rep}}| > TL \to$ `Fail` first; only if $|E_{\text{rep}}| \le TL$ and `TUR <= 3.0` applies `simple_acceptance_low_tur_action` (default `"not_evaluable"`, optional `"fail"` / `"warn_only"`).
- `BINARY_GUARD_BAND` (`specific`): $w = r \cdot U_{\text{rep}}, AL = TL - w$. $|E_{\text{rep}}| > TL \to$ `Fail`; otherwise if $AL \le 0 \to$ `Not Evaluable (AL<=0)`.
- `BINARY_GLOBAL_2PCT` (`global`, requires `controlled_population_declared == true`): $AL = \sqrt{TL^2 - U_{\text{rep}}^2}$; $U_{\text{rep}} \ge TL \to$ `Fail`.
- `NON_BINARY_GUARD_BAND` (recommended default, `specific`, $w = r \cdot U_{\text{rep}}, r = 1$):
  - $|E_{\text{rep}}| \le TL - w$ → `Pass`
  - $TL - w < |E_{\text{rep}}| \le TL$ → `Conditional Pass`
  - $TL < |E_{\text{rep}}| \le TL + w$ → `Conditional Fail`
  - $|E_{\text{rep}}| > TL + w$ → `Fail`

### 6.3 Overall Verdict & Adjustment Advisory
- Severity order: $\text{FAIL} > \text{CONDITIONAL FAIL} > \text{NOT EVALUABLE} > \text{CONDITIONAL PASS} > \text{PASS}$.
- Internal adjustment advisory (As-Found, valid temp window): any `Fail` / `Conditional Fail` or $|E_{\text{rep}}| > 50\% \cdot TL_{\text{1 Year}}$ triggers `Recommend Adjustment`. TXT reports mark this as internal lab guidance rather than an ISO/IEC 17025 §7.8.7 certificate opinion/interpretation.

---

## 7. Input Schema & Exported Reports

### 7.1 Input Files
- `run_metadata.json` (no `NaN` / `Infinity`): requires `calibration_date`, `calibration_phase`, `environment`, `dut_info` (with `terminal`), `dut_config` (with 5-range `input_impedance`), `reference_standard` (with `spec_conformity_confirmed`, `spec_conformity_record_id`, `cert_cal_date`, `cert_due_date`, `dc_zeros_days_ago`), and `decision_rule`.
- `raw_readings.csv` and `zero_verification.csv`: required columns `point_id, range_id, point_type, nominal_v, ref_actual_v, ref_mode, reading_index, reading_v, math_null_applied, math_null_ref_v`; optional columns `terminal`, `forced_5720a_range`.

### 7.2 Standard `run_metadata.json` Template (`v1.0.0`)

```json
{
  "run_id": "CAL-2026-1127-34401A-001",
  "calibration_date": "2026-11-27",
  "operator": "Calibration Technician",
  "verifier": "Lead Metrologist",
  "calibration_phase": "As-Found",
  "reference_mode": "SPEC_NOMINAL",
  "is_new_acceptance": false,
  "use_90d_spec": false,
  "force_24h_spec": false,
  "allow_low_n": false,
  "require_math_null_for_dcv": true,
  "allow_partial_plan": false,
  "thermal_emf_halfwidth_uV": 0.2,
  "environment": {
    "lab_temp_c": 22.5,
    "std_tcal_c": 21.8,
    "rel_humidity_pct": 48.0
  },
  "dut_info": {
    "manufacturer": "Keysight / Agilent",
    "model": "34401A",
    "serial_number": "MY47012345",
    "terminal": "Front"
  },
  "dut_config": {
    "warmup_hours": 2.5,
    "digits": 6.5,
    "nplc": 100,
    "autozero": true,
    "input_impedance": {
      "100mV": ">10GOhm",
      "1V": ">10GOhm",
      "10V": ">10GOhm",
      "100V": "10MOhm",
      "1000V": "10MOhm"
    }
  },
  "reference_standard": {
    "manufacturer": "Fluke",
    "model": "5720A Series II",
    "serial_number": "7654321",
    "cert_id": "MSL-2026-5720A-001",
    "cert_cal_date": "2026-06-30",
    "cert_due_date": "2027-06-30",
    "dc_zeros_days_ago": 12,
    "spec_conformity_confirmed": true,
    "spec_conformity_record_id": "VER-2026-5720A-001"
  },
  "decision_rule": {
    "rule_id": "NON_BINARY_GUARD_BAND",
    "guard_band_factor_r": 1.0,
    "risk_type": "specific",
    "statistical_assumption": "Exact continuous Student-t + Rectangular/Triangular convolution (p=95.45%, GUM G.4.1 Note 1); conformity evaluated on GUM 7.2.6 matched E_rep and ceiling U_rep",
    "agreed_with_customer": true
  }
}
```

### 7.3 Exported Files (Overwrite-Protected by Default)
1. `calibration_results.csv`: per-point uncertainty components, degrees of freedom, coverage factor, rounded values, and verdicts.
2. `calibration_report.json`: audit archive with versions, input file SHA-256 hashes, metadata snapshot, and full results.
3. `calibration_summary.txt`: plain-text summary table without ANSI escape codes.

---

## 8. Laboratory Software Validation (ISO/IEC 17025 §7.11.2)

> Note: The author currently does not have physical access to a Keysight 34401A DMM or Fluke 5720A calibrator for bench verification. This release (`v1.0.0`) has been checked via code review, 9 built-in unit tests, a 36-point simulated demo, and Monte Carlo coverage simulations. Users and accredited laboratories should perform independent bench validation under ISO/IEC 17025 §7.11.2 before issuing calibration certificates:

1. Document intended use, scope, disabled modes, and record SHA-256 hashes of the validated files (see `CHECKSUMS.sha256`).
2. Verify Null register and CSV reading resolution on hardware: execute `Math Null` on a 34401A, check `MATH MENU → 2: NULL VALUE` (Service Guide p. 38) to confirm its digits match the 6½-digit display step $d$, and confirm CSV readings are logged at the same resolution (the `span <= d` criterion depends on this premise).
3. Run a full 36-point dataset from an actual 34401A and cross-check representative points (low range, cross-range 10%, full scale, and zero) against independent hand calculations or a controlled spreadsheet. Monte Carlo coverage evidence for the zero/null model is provided in `validation/null_model_mc_coverage.csv` (generated by `validation/mc_null_model.py`).
4. Exercise key compliance gates (§6.4.4 confirmation, temperature window, certificate dates and 366-day age, Front/Rear consistency, zero closure, dirty data rejection, and overwrite protection).
5. Obtain Technical Manager review and release authorization prior to routine use.

---

## 9. Copyright, License & Disclaimer

- Copyright: `Copyright (C) 2026 Yunqi Wang`.
- License: Released under the GNU General Public License v3.0 or later (`GPL-3.0-or-later`); the full license text is in [`LICENSE`](LICENSE). You are free to use, study, modify, and redistribute this software. If you distribute this software or a modified version, you must keep the copyright and license notices, license it under the same GPL terms, and make the corresponding source code available. Modifications kept for internal use only (e.g., within your own laboratory) do not have to be published.
- Disclaimer: This software is provided "AS IS", without warranty of any kind, express or implied. The author accepts no liability for measurement errors or compliance issues arising from unvalidated use.

---

## 10. Contact

- Author: Yunqi Wang
- Email: `wangyunqi907@gmail.com`

Technical feedback, bench validation results, and metrology discussions are welcome by email. I am a New Zealand resident currently looking for electrical metrology or calibration technician/engineer opportunities in New Zealand — if your laboratory has an opening, I would be glad to hear from you.