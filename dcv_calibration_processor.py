#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Offline DC voltage calibration processor for Keysight 34401A (Fluke 5720A reference).
校准离线数据处理、测量不确定度评定与符合性判定工具

Version   : 1.0.0 (release candidate, pending laboratory validation)
Requires  : Python 3.8+ (standard library only)
Author    : Yunqi Wang <wangyunqi907@gmail.com>
Copyright : Copyright (C) 2026 Yunqi Wang
License   : GNU General Public License v3.0 or later

This program is free software: you can redistribute it and/or modify it under the terms of
the GNU General Public License as published by the Free Software Foundation, either version 3
of the License, or (at your option) any later version. This program is distributed WITHOUT ANY
WARRANTY; see the GNU General Public License for more details. You should have received a copy
of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>.
SPDX-License-Identifier: GPL-3.0-or-later

References:
  - Keysight 34401A Service Guide, Ed. 9 (Aug 2014)
  - Fluke 5700A/5720A Series II Extended Specifications (2012)
  - JCGM 100:2008 (GUM) & EA-4/02 M:2013
  - EURAMET cg-15 v3.0 (02/2015)
  - ILAC-G8:09/2019 & ISO/IEC 17025:2017

Usage:
  # Run built-in tests
  python dcv_calibration_processor.py --self-test

  # Generate simulated data in demo_data/ and run the 36-point workflow
  python dcv_calibration_processor.py --demo --out demo_out

  # Run on your own measurement files (replace paths as needed)
  python dcv_calibration_processor.py \
    --meta your_data/run_metadata.json \
    --readings your_data/raw_readings.csv \
    --zeros your_data/zero_verification.csv \
    --out output_reports
"""
import argparse
import csv
import hashlib
import json
import math
import os
import random
import sys
import tempfile
import unittest
from dataclasses import dataclass, field
from datetime import date, datetime, timezone
from decimal import Decimal, ROUND_CEILING, ROUND_HALF_UP
from typing import Any, Dict, List, Optional, Set, Tuple


# =============================================================================
# 1. Instrument specifications
# =============================================================================

SOFTWARE_VERSION = "1.0.0-rc.1"
DUT_SPEC_VERSION = "Keysight_34401A_ServiceGuide_Ed9_2014"
REF_SPEC_VERSION = "Fluke_5720A_SeriesII_ExtendedSpecs_2012"
POINT_PLAN_VERSION = "CG15_v3_plus_Keysight_34401A_5Zero_31Gain"

ALL_DUT_RANGES: Tuple[str, ...] = ("100mV", "1V", "10V", "100V", "1000V")
TARGET_COVERAGE_PROB = 0.9545  # ~95% coverage (normal k=2.00, EA-4/02 Table E.1)

# 12-point Gauss-Legendre nodes and weights on [-1, 1]
_GL12_NODES: Tuple[float, ...] = (
    -0.98156063424671925069, -0.90411725637047485668, -0.76990267419430468704,
    -0.58731795428661744730, -0.36783149899818019375, -0.12523340851146891547,
     0.12523340851146891547,  0.36783149899818019375,  0.58731795428661744730,
     0.76990267419430468704,  0.90411725637047485668,  0.98156063424671925069,
)
_GL12_WEIGHTS: Tuple[float, ...] = (
     0.04717533638651182719,  0.10693932599531843096,  0.16007832854334622633,
     0.20316742672306592175,  0.23349253653835480876,  0.24914704581340278500,
     0.24914704581340278500,  0.23349253653835480876,  0.20316742672306592175,
     0.16007832854334622633,  0.10693932599531843096,  0.04717533638651182719,
)


@dataclass(frozen=True)
class DutRangeSpec:
    range_id: str
    range_v: float                  # Full scale in Volts
    resolution_v: float             # 6.5-digit display step in Volts
    max_input_v: float              # Max input (20% overrange except 1000 Vdc)
    requires_high_z: bool           # True for 100 mV, 1 V, 10 V (>10 GOhm)
    spec_24h: Tuple[str, str]       # (% of reading, % of range) as Decimal strings
    spec_90d: Tuple[str, str]
    spec_1y: Tuple[str, str]
    zero_limit_24h_v: str           # Zero limits in Volts (Service Guide p. 68)
    zero_limit_90d_v: str
    zero_limit_1y_v: str


DUT_34401A_DCV_SPECS: Dict[str, DutRangeSpec] = {
    "100mV": DutRangeSpec(
        range_id="100mV", range_v=0.1, resolution_v=1e-7, max_input_v=0.12,
        requires_high_z=True,
        spec_24h=("0.0030", "0.0030"), spec_90d=("0.0040", "0.0035"), spec_1y=("0.0050", "0.0035"),
        zero_limit_24h_v="3.0e-6", zero_limit_90d_v="3.5e-6", zero_limit_1y_v="3.5e-6",
    ),
    "1V": DutRangeSpec(
        range_id="1V", range_v=1.0, resolution_v=1e-6, max_input_v=1.2,
        requires_high_z=True,
        spec_24h=("0.0020", "0.0006"), spec_90d=("0.0030", "0.0007"), spec_1y=("0.0040", "0.0007"),
        zero_limit_24h_v="6.0e-6", zero_limit_90d_v="7.0e-6", zero_limit_1y_v="7.0e-6",
    ),
    "10V": DutRangeSpec(
        range_id="10V", range_v=10.0, resolution_v=1e-5, max_input_v=12.0,
        requires_high_z=True,
        spec_24h=("0.0015", "0.0004"), spec_90d=("0.0020", "0.0005"), spec_1y=("0.0035", "0.0005"),
        zero_limit_24h_v="40.0e-6", zero_limit_90d_v="50.0e-6", zero_limit_1y_v="50.0e-6",
    ),
    "100V": DutRangeSpec(
        range_id="100V", range_v=100.0, resolution_v=1e-4, max_input_v=120.0,
        requires_high_z=False,
        spec_24h=("0.0020", "0.0006"), spec_90d=("0.0035", "0.0006"), spec_1y=("0.0045", "0.0006"),
        zero_limit_24h_v="600.0e-6", zero_limit_90d_v="600.0e-6", zero_limit_1y_v="600.0e-6",
    ),
    "1000V": DutRangeSpec(
        range_id="1000V", range_v=1000.0, resolution_v=1e-3, max_input_v=1000.0,
        requires_high_z=False,
        spec_24h=("0.0020", "0.0006"), spec_90d=("0.0035", "0.0010"), spec_1y=("0.0045", "0.0010"),
        zero_limit_24h_v="6.0e-3", zero_limit_90d_v="10.0e-3", zero_limit_1y_v="10.0e-3",
    ),
}


@dataclass(frozen=True)
class Fluke5720ARangeSpec:
    range_id: str
    max_v: float
    min_v: float
    resolution_v: float
    abs_1y_95: Tuple[float, float]  # (ppm of output, floor uV) at 95% confidence


FLUKE_5720A_DCV_SPECS: List[Fluke5720ARangeSpec] = [
    Fluke5720ARangeSpec("220mV", 0.22, 0.0, 1e-8, (7.5, 0.4)),
    Fluke5720ARangeSpec("2.2V", 2.2, 0.0, 1e-7, (5.0, 0.7)),
    Fluke5720ARangeSpec("11V", 11.0, 0.0, 1e-6, (3.5, 2.5)),
    Fluke5720ARangeSpec("22V", 22.0, 0.0, 1e-6, (3.5, 4.0)),
    Fluke5720ARangeSpec("220V", 220.0, 0.0, 1e-5, (5.0, 40.0)),
    Fluke5720ARangeSpec("1100V", 1100.0, 100.0, 1e-4, (6.5, 400.0)),
]

SPEC_NOMINAL_MODES = ("SPEC_NOMINAL", "5720A_SPEC_95")  # 5720A_SPEC_95 accepted as alias
VALID_GAIN_REF_MODES = ("SPEC_NOMINAL", "5720A_SPEC_95")
VALID_TOP_REF_MODES = ("SPEC_NOMINAL",)


def select_5720a_dcv_range(voltage_v: float, forced_range_id: Optional[str] = None) -> Fluke5720ARangeSpec:
    """Select the lowest Fluke 5720A range covering voltage_v, unless forced."""
    abs_v = abs(voltage_v)
    if forced_range_id:
        for spec in FLUKE_5720A_DCV_SPECS:
            if spec.range_id == forced_range_id:
                if abs_v > spec.max_v + 1e-12 or abs_v < spec.min_v - 1e-12:
                    raise ValueError(
                        f"Voltage {voltage_v} V outside forced 5720A range {forced_range_id} "
                        f"[{spec.min_v}, {spec.max_v}] V."
                    )
                return spec
        raise ValueError(f"Unknown Fluke 5720A range_id: {forced_range_id!r}")

    for spec in FLUKE_5720A_DCV_SPECS:
        if abs_v <= spec.max_v + 1e-12:
            return spec
    raise ValueError(f"Voltage {voltage_v} V exceeds Fluke 5720A max DCV output (1100 V).")


def calc_5720a_std_uncertainty_v(
    applied_v: float,
    mode: str = "SPEC_NOMINAL",
    forced_range_id: Optional[str] = None,
    cert_u_v: Optional[float] = None,
    cert_k: Optional[float] = None,
    drift_halfwidth_v: Optional[float] = None,
) -> Tuple[float, str, str]:
    """Return (u_ref_v, range_id, description) for the Fluke 5720A output."""
    r_spec = select_5720a_dcv_range(applied_v, forced_range_id)
    abs_v = abs(applied_v)

    if mode in SPEC_NOMINAL_MODES:
        ppm, floor_uv = r_spec.abs_1y_95
        u_ref = (abs_v * ppm * 1e-6 + floor_uv * 1e-6) / 1.96
        return u_ref, r_spec.range_id, f"5720A {r_spec.range_id} 1y 95% Abs Spec (SPEC_NOMINAL, Normal k=1.96)"

    if mode == "CERT_PLUS_DRIFT":
        raise ValueError(
            "Reference mode 'CERT_PLUS_DRIFT' is not yet validated and is disabled in v1.0.0-rc.1. "
            "Use 'SPEC_NOMINAL'."
        )

    raise ValueError(
        f"Unsupported reference uncertainty mode: {mode!r}. Allowed: {VALID_GAIN_REF_MODES}."
    )


def get_dut_tolerance_decimal_v(
    range_id: str,
    nominal_v: float,
    spec_basis: str,
    is_zero_point: bool = False,
) -> Decimal:
    """Compute positive tolerance limit TL (V) in Decimal from nominal_v."""
    if range_id not in DUT_34401A_DCV_SPECS:
        raise ValueError(f"Unknown 34401A range_id: {range_id!r}")
    spec = DUT_34401A_DCV_SPECS[range_id]

    if is_zero_point:
        limits = {"1_Year": spec.zero_limit_1y_v, "90_Day": spec.zero_limit_90d_v, "24_Hour": spec.zero_limit_24h_v}
        if spec_basis not in limits:
            raise ValueError(f"Unknown spec_basis: {spec_basis!r}")
        return Decimal(limits[spec_basis])

    specs_map = {"1_Year": spec.spec_1y, "90_Day": spec.spec_90d, "24_Hour": spec.spec_24h}
    if spec_basis not in specs_map:
        raise ValueError(f"Unknown spec_basis: {spec_basis!r}")
    a_rdg_s, a_rng_s = specs_map[spec_basis]
    v_dec = abs(Decimal(f"{nominal_v:.12g}"))
    r_dec = Decimal(f"{spec.range_v:.12g}")
    return (Decimal(a_rdg_s) / Decimal("100")) * v_dec + (Decimal(a_rng_s) / Decimal("100")) * r_dec


def get_dut_tolerance_v(
    range_id: str,
    nominal_v: float,
    spec_basis: str,
    is_zero_point: bool = False,
) -> float:
    return float(get_dut_tolerance_decimal_v(range_id, nominal_v, spec_basis, is_zero_point))


# =============================================================================
# 2. Default calibration point plans
# =============================================================================

@dataclass(frozen=True)
class CalibrationPointDef:
    point_id: str
    range_id: str
    nominal_v: float
    point_type: str                 # "ZERO_SHORT" or "DCV_GAIN"
    expected_5720a_range: Optional[str]


def build_32pt_dcv_plan(include_100mv_zero: bool = True) -> List[CalibrationPointDef]:
    mv_pts = [0.0, 0.010, 0.050, 0.090, 0.100, -0.090] if include_100mv_zero else [0.010, 0.050, 0.090, 0.100, -0.090]
    raw_spec = [
        ("100mV", mv_pts),
        ("1V",    [0.1, 0.5, 0.9, 1.0, -0.9]),
        ("10V",   [1.0, -1.0, 3.0, 5.0, -5.0, 7.0, -7.0, 9.0, -9.0, 10.0, -10.0]),
        ("100V",  [10.0, 50.0, 90.0, 100.0, -90.0]),
        ("1000V", [100.0, 500.0, 900.0, 1000.0, -900.0]),
    ]
    points: List[CalibrationPointDef] = []
    seq = 1
    for range_id, voltages in raw_spec:
        for v in voltages:
            is_zero = abs(v) == 0.0
            sign_tag = "0" if is_zero else ("P" if v > 0 else "N")
            if range_id == "100mV":
                val_tag = f"{int(round(abs(v) * 1000))}mV"
            elif abs(v) < 1.0 and not is_zero:
                val_tag = f"{abs(v):.1f}V".replace(".", "p")
            else:
                val_tag = f"{int(round(abs(v)))}V"
            pid = f"DCV_{seq:02d}_{range_id}_{sign_tag}{val_tag}"
            points.append(
                CalibrationPointDef(
                    point_id=pid,
                    range_id=range_id,
                    nominal_v=v,
                    point_type="ZERO_SHORT" if is_zero else "DCV_GAIN",
                    expected_5720a_range=None if is_zero else select_5720a_dcv_range(v).range_id,
                )
            )
            seq += 1
    assert len(points) == (32 if include_100mv_zero else 31)
    return points


def build_5range_zero_plan() -> List[CalibrationPointDef]:
    return [
        CalibrationPointDef(f"ZERO_{i:02d}_{r}", r, 0.0, "ZERO_SHORT", None)
        for i, r in enumerate(ALL_DUT_RANGES, start=1)
    ]


# =============================================================================
# 3. Metadata and CSV validation
# =============================================================================

class ValidationError(Exception):
    """Raised when input metadata or CSV data fails validation."""


@dataclass
class MetadataCheckResult:
    metadata: Dict[str, Any]
    spec_basis: str
    reference_mode: str             # "SPEC_NOMINAL" (CERT_ACTUAL disabled in v1.0.0-rc.1)
    spec_conformity_record_id: str  # ISO/IEC 17025 §6.4.4 pre-use conformity record ID
    terminal: str                   # "Front" or "Rear"
    temp_status: str
    decision_rule_id: str
    guard_band_factor_r: float
    risk_type: str
    statistical_assumption: str
    simple_acceptance_low_tur_action: str
    thermal_emf_halfwidth_v: float
    min_readings: int
    require_math_null_for_dcv: bool
    allow_partial_plan: bool
    cert_cal_age_days: Optional[int]
    warnings: List[str] = field(default_factory=list)
    errors: List[str] = field(default_factory=list)


@dataclass
class RawPointData:
    point_id: str
    range_id: str
    point_type: str
    nominal_v: float
    ref_actual_v: float
    ref_mode: str
    readings_v: List[float]
    math_null_applied: bool
    math_null_ref_v: Optional[float]
    terminal: Optional[str] = None
    forced_5720a_range: Optional[str] = None
    cert_u_v: Optional[float] = None
    cert_k: Optional[float] = None
    drift_halfwidth_v: Optional[float] = None


REQUIRED_CSV_COLUMNS = [
    "point_id", "range_id", "point_type", "nominal_v", "ref_actual_v",
    "ref_mode", "reading_index", "reading_v", "math_null_applied", "math_null_ref_v",
]

VALID_DECISION_RULES = (
    "NONE", "SIMPLE_ACCEPTANCE", "BINARY_GUARD_BAND", "BINARY_GLOBAL_2PCT", "NON_BINARY_GUARD_BAND"
)
VALID_LOW_TUR_ACTIONS = ("not_evaluable", "fail", "warn_only")


def _sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _reject_json_constant(const_str: str) -> Any:
    raise ValidationError(f"Forbidden non-finite JSON constant detected: {const_str!r}.")


def _check_finite_number(val: Any, field_name: str, errors: List[str]) -> Optional[float]:
    if val is None or isinstance(val, bool) or not isinstance(val, (int, float)):
        errors.append(f"Field '{field_name}' must be a finite numeric value (got {val!r}).")
        return None
    f = float(val)
    if not math.isfinite(f):
        errors.append(f"Field '{field_name}' must be finite (got {val!r}).")
        return None
    return f


def _check_dict(parent: Dict[str, Any], key: str, errors: List[str]) -> Dict[str, Any]:
    val = parent.get(key)
    if not isinstance(val, dict):
        errors.append(f"Field '{key}' must be a JSON object (got {type(val).__name__}).")
        return {}
    return val


def _check_iso_date(val: Any, field_name: str, errors: List[str]) -> Optional[date]:
    if not isinstance(val, str) or not val.strip():
        errors.append(f"Missing mandatory ISO date field '{field_name}'.")
        return None
    try:
        return date.fromisoformat(val.strip())
    except ValueError as exc:
        errors.append(f"Invalid ISO date '{field_name}': {exc}")
        return None


def _parse_bool(val: str, line_no: int, col: str) -> bool:
    s = val.strip().lower()
    if s in ("true", "1", "yes"):
        return True
    if s in ("false", "0", "no"):
        return False
    raise ValidationError(f"Line {line_no}, column '{col}': invalid boolean {val!r}.")


def _parse_float(val: str, line_no: int, col: str) -> float:
    try:
        f = float(val.strip())
    except ValueError as exc:
        raise ValidationError(f"Line {line_no}, column '{col}': non-numeric {val!r}.") from exc
    if not math.isfinite(f):
        raise ValidationError(f"Line {line_no}, column '{col}': NaN/Inf forbidden ({val!r}).")
    return f


def load_and_validate_metadata(json_path: str) -> MetadataCheckResult:
    """Load and validate run_metadata.json."""
    with open(json_path, "r", encoding="utf-8") as f:
        meta = json.load(f, parse_constant=_reject_json_constant)

    if not isinstance(meta, dict):
        raise ValidationError(f"Metadata JSON root must be an object (got {type(meta).__name__}).")

    warnings: List[str] = []
    errors: List[str] = []

    # 1. Phase, Reference Mode & Spec Basis
    phase = meta.get("calibration_phase")
    if phase not in ("As-Found", "As-Left"):
        errors.append(f"Invalid calibration_phase: {phase!r} (must be 'As-Found' or 'As-Left').")

    reference_mode = str(meta.get("reference_mode", "SPEC_NOMINAL")).strip()
    if reference_mode == "CERT_ACTUAL":
        errors.append(
            "reference_mode='CERT_ACTUAL' is not yet validated and is disabled in v1.0.0-rc.1. "
            "Use 'SPEC_NOMINAL'."
        )
    elif reference_mode not in VALID_TOP_REF_MODES:
        errors.append(f"Invalid reference_mode: {reference_mode!r} (allowed: {VALID_TOP_REF_MODES}).")

    for b_field in ("is_new_acceptance", "use_90d_spec", "force_24h_spec",
                    "allow_low_n", "require_math_null_for_dcv", "allow_partial_plan"):
        if b_field in meta and not isinstance(meta[b_field], bool):
            errors.append(f"Field '{b_field}' must be boolean (got {meta[b_field]!r}).")

    is_new_acceptance = bool(meta.get("is_new_acceptance", False))
    use_90d_spec = bool(meta.get("use_90d_spec", False))
    force_24h_spec = bool(meta.get("force_24h_spec", False))
    allow_low_n = bool(meta.get("allow_low_n", False))
    require_math_null_for_dcv = bool(meta.get("require_math_null_for_dcv", True))
    allow_partial_plan = bool(meta.get("allow_partial_plan", False))

    min_readings = 2 if allow_low_n else 10
    if allow_low_n:
        warnings.append("allow_low_n=true enabled; Type A reliability (<10 readings) relies on continuous Student-t k.")

    if force_24h_spec:
        spec_basis = "24_Hour"
        warnings.append("24-Hour spec selected; valid only within 22-24 degC immediately after adjustment.")
    elif is_new_acceptance:
        spec_basis = "90_Day"
    elif use_90d_spec:
        spec_basis = "90_Day"
        warnings.append("90-Day spec selected by customer agreement outside new-instrument acceptance.")
    else:
        spec_basis = "1_Year"

    # 2. Temperature window (no-TC assumption):
    #    19.0 <= std_tcal_c <= 24.0, 18.0 <= lab_temp_c <= 28.0, |lab_temp_c - std_tcal_c| <= 5.0
    env = _check_dict(meta, "environment", errors)
    lab_temp = _check_finite_number(env.get("lab_temp_c"), "environment.lab_temp_c", errors)
    std_tcal = _check_finite_number(env.get("std_tcal_c"), "environment.std_tcal_c", errors)
    rh_pct = _check_finite_number(env.get("rel_humidity_pct"), "environment.rel_humidity_pct", errors)

    if lab_temp is None or std_tcal is None:
        temp_status = "OUT_OF_CONTROL_WINDOW"
    else:
        delta_t = abs(lab_temp - std_tcal)
        tcal_ok = 19.0 <= std_tcal <= 24.0
        delta_ok = delta_t <= 5.0 + 1e-12
        if spec_basis == "24_Hour":
            if tcal_ok and (22.0 <= lab_temp <= 24.0) and delta_ok:
                temp_status = "WITHIN_24H_WINDOW"
            else:
                temp_status = "OUT_OF_CONTROL_WINDOW"
                warnings.append(
                    f"24-Hour window violated (lab={lab_temp} degC, std_tcal={std_tcal} degC, |dT|={delta_t:.2f} degC; "
                    "requires 19<=t_cal<=24, 22<=T<=24, |T-t_cal|<=5). Conformity halted (Not Evaluable)."
                )
        else:
            if tcal_ok and (18.0 <= lab_temp <= 28.0) and delta_ok:
                temp_status = "WITHIN_NO_TC_WINDOW"
            else:
                temp_status = "OUT_OF_CONTROL_WINDOW"
                warnings.append(
                    f"No-TC window violated (lab={lab_temp} degC, std_tcal={std_tcal} degC, |dT|={delta_t:.2f} degC; "
                    "requires 19<=t_cal<=24, 18<=T<=28, |T-t_cal|<=5). Conformity halted (Not Evaluable)."
                )

    if rh_pct is not None and (rh_pct < 0.0 or rh_pct >= 80.0):
        errors.append(f"Relative humidity {rh_pct}% is outside the [0, 80)% operating range.")

    # 3. DUT info and 34401A configuration
    dut_info = _check_dict(meta, "dut_info", errors)
    terminal = dut_info.get("terminal")
    if terminal not in ("Front", "Rear"):
        errors.append(
            f"Mandatory field 'dut_info.terminal' must be explicitly 'Front' or 'Rear' (got {terminal!r})."
        )
        terminal_clean = ""
    else:
        terminal_clean = terminal

    dut_cfg = _check_dict(meta, "dut_config", errors)
    warmup_h = _check_finite_number(dut_cfg.get("warmup_hours"), "dut_config.warmup_hours", errors)
    if warmup_h is not None:
        if warmup_h < 1.0:
            errors.append(f"34401A warm-up {warmup_h} h < 1.0 h minimum requirement.")
        elif warmup_h < 2.0:
            warnings.append(f"34401A warm-up {warmup_h} h is below the recommended 2.0 h.")

    digits_val = _check_finite_number(dut_cfg.get("digits"), "dut_config.digits", errors)
    if digits_val is not None and digits_val != 6.5:
        errors.append(f"34401A must be set to 6.5 digits (got {digits_val!r}).")

    nplc_val = _check_finite_number(dut_cfg.get("nplc"), "dut_config.nplc", errors)
    if nplc_val is not None and nplc_val not in (10.0, 100.0):
        errors.append(f"34401A 6.5-digit DCV requires NPLC 10 or 100 (got {nplc_val!r}).")

    if dut_cfg.get("autozero") is not True:
        errors.append("34401A Autozero must be ON (True).")

    imp_map = _check_dict(dut_cfg, "input_impedance", errors)
    for rng_id, spec in DUT_34401A_DCV_SPECS.items():
        val = str(imp_map.get(rng_id, "")).strip()
        if spec.requires_high_z:
            if val not in (">10GOhm", "AUTO_>10GOhm", ">10 GOhm"):
                errors.append(
                    f"34401A {rng_id} input_impedance must be '>10GOhm' (got {val!r}) "
                    "to prevent 5 ppm loading error on Fluke 5720A 220 mV (50 Ohm) range."
                )
        else:
            if val not in ("10MOhm", "10 MOhm"):
                errors.append(f"34401A {rng_id} fixed input_impedance must be '10MOhm' (got {val!r}).")

    # 4. Fluke 5720A calibration validity and pre-use spec check
    std_cfg = _check_dict(meta, "reference_standard", errors)
    if std_cfg.get("spec_conformity_confirmed") is not True:
        errors.append(
            "'reference_standard.spec_conformity_confirmed' must be true before using SPEC_NOMINAL "
            "(ISO/IEC 17025 §6.4.4)."
        )
    conf_rec_raw = std_cfg.get("spec_conformity_record_id")
    if not isinstance(conf_rec_raw, str) or not conf_rec_raw.strip():
        errors.append(
            "'reference_standard.spec_conformity_record_id' must be a non-empty verification record ID "
            "(ISO/IEC 17025 §6.4.4)."
        )
        spec_conformity_record_id = ""
    else:
        spec_conformity_record_id = conf_rec_raw.strip()

    dc_zeros_days = _check_finite_number(std_cfg.get("dc_zeros_days_ago"), "reference_standard.dc_zeros_days_ago", errors)
    if dc_zeros_days is not None and (dc_zeros_days < 0.0 or dc_zeros_days > 30.0):
        errors.append(f"Fluke 5720A DC Zeros days ago ({dc_zeros_days}) outside valid [0, 30] days window.")

    cal_d = _check_iso_date(meta.get("calibration_date"), "calibration_date", errors)
    std_cal_d = _check_iso_date(std_cfg.get("cert_cal_date"), "reference_standard.cert_cal_date", errors)
    std_due_d = _check_iso_date(std_cfg.get("cert_due_date"), "reference_standard.cert_due_date", errors)

    cert_cal_age_days: Optional[int] = None
    if std_cal_d is not None and std_due_d is not None and std_cal_d > std_due_d:
        errors.append(f"Fluke 5720A cert_cal_date ({std_cal_d}) is later than cert_due_date ({std_due_d}).")
    if cal_d is not None and std_due_d is not None and cal_d > std_due_d:
        errors.append(f"Fluke 5720A certificate expired on {std_due_d} (run date {cal_d}).")
    if cal_d is not None and std_cal_d is not None:
        cert_cal_age_days = (cal_d - std_cal_d).days
        if cert_cal_age_days < 0:
            errors.append(f"calibration_date ({cal_d}) precedes Fluke 5720A cert_cal_date ({std_cal_d}).")

    # 5. Decision rule and risk metadata
    rule_cfg = _check_dict(meta, "decision_rule", errors)
    rule_id = rule_cfg.get("rule_id")
    if not isinstance(rule_id, str) or rule_id not in VALID_DECISION_RULES:
        errors.append(f"Field 'decision_rule.rule_id' must be one of {VALID_DECISION_RULES} (got {rule_id!r}).")
        rule_id = "NONE"

    risk_type = str(rule_cfg.get("risk_type", "none" if rule_id == "NONE" else "")).strip().lower()
    stat_assumption = str(
        rule_cfg.get(
            "statistical_assumption",
            "Exact continuous Student-t + Rectangular/Triangular convolution (p=95.45%, GUM G.4.1 Note 1); "
            "conformity evaluated on GUM 7.2.6 matched E_rep and ceiling U_rep"
        )
    ).strip()
    low_tur_action = str(rule_cfg.get("simple_acceptance_low_tur_action", "not_evaluable")).strip().lower()

    if rule_id != "NONE":
        if rule_cfg.get("agreed_with_customer") is not True:
            errors.append(
                "'decision_rule.agreed_with_customer' must be true when requesting a conformity statement."
            )
        if rule_id == "BINARY_GLOBAL_2PCT":
            if risk_type != "global":
                errors.append("BINARY_GLOBAL_2PCT requires decision_rule.risk_type == 'global'.")
            if rule_cfg.get("controlled_population_declared") is not True:
                errors.append(
                    "BINARY_GLOBAL_2PCT requires decision_rule.controlled_population_declared == true."
                )
        else:
            if risk_type != "specific":
                errors.append(
                    f"Decision rule {rule_id!r} requires decision_rule.risk_type == 'specific' (got {risk_type!r})."
                )

    if rule_id == "SIMPLE_ACCEPTANCE" and low_tur_action not in VALID_LOW_TUR_ACTIONS:
        errors.append(
            f"decision_rule.simple_acceptance_low_tur_action must be one of {VALID_LOW_TUR_ACTIONS} "
            f"(got {low_tur_action!r})."
        )

    gb_r = 0.0
    if rule_id in ("BINARY_GUARD_BAND", "NON_BINARY_GUARD_BAND"):
        r_val = _check_finite_number(rule_cfg.get("guard_band_factor_r"), "decision_rule.guard_band_factor_r", errors)
        if r_val is not None:
            if r_val < 0.0:
                errors.append(f"Field 'decision_rule.guard_band_factor_r' must be >= 0 (got {r_val}).")
            else:
                gb_r = r_val
    elif "guard_band_factor_r" in rule_cfg and rule_cfg["guard_band_factor_r"] is not None:
        r_val = _check_finite_number(rule_cfg.get("guard_band_factor_r"), "decision_rule.guard_band_factor_r", errors)
        if r_val is not None and r_val < 0.0:
            errors.append(f"Field 'decision_rule.guard_band_factor_r' must be >= 0 (got {r_val}).")

    if "thermal_emf_halfwidth_uV" in meta:
        emf_raw, emf_field = meta["thermal_emf_halfwidth_uV"], "thermal_emf_halfwidth_uV"
    elif "zero_emf_halfwidth_uV" in meta:
        emf_raw, emf_field = meta["zero_emf_halfwidth_uV"], "zero_emf_halfwidth_uV"
    else:
        emf_raw, emf_field = 0.2, "thermal_emf_halfwidth_uV"

    emf_uv = _check_finite_number(emf_raw, emf_field, errors)
    if emf_uv is not None and emf_uv < 0.0:
        errors.append(f"Field '{emf_field}' must be >= 0 (got {emf_uv}).")
    thermal_emf_v = (emf_uv * 1e-6) if (emf_uv is not None and emf_uv >= 0.0) else 0.2e-6

    return MetadataCheckResult(
        metadata=meta,
        spec_basis=spec_basis,
        reference_mode=reference_mode,
        spec_conformity_record_id=spec_conformity_record_id,
        terminal=terminal_clean,
        temp_status=temp_status,
        decision_rule_id=rule_id,
        guard_band_factor_r=gb_r,
        risk_type=risk_type,
        statistical_assumption=stat_assumption,
        simple_acceptance_low_tur_action=low_tur_action,
        thermal_emf_halfwidth_v=thermal_emf_v,
        min_readings=min_readings,
        require_math_null_for_dcv=require_math_null_for_dcv,
        allow_partial_plan=allow_partial_plan,
        cert_cal_age_days=cert_cal_age_days,
        warnings=warnings,
        errors=errors,
    )


def load_and_validate_readings_csv(
    csv_path: str,
    min_readings: int = 10,
    require_math_null_for_dcv: bool = True,
    audit_warnings: Optional[List[str]] = None,
) -> List[RawPointData]:
    """
    Load and validate raw readings CSV.
    Under SPEC_NOMINAL, blank ref_actual_v defaults to nominal_v and mismatched values are rejected.
    If a 'terminal' column is present, every row must specify 'Front' or 'Rear'.
    """
    with open(csv_path, "r", encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        if reader.fieldnames is None:
            raise ValidationError(f"Empty CSV file: {csv_path}")
        missing = [c for c in REQUIRED_CSV_COLUMNS if c not in reader.fieldnames]
        if missing:
            raise ValidationError(f"CSV '{csv_path}' missing required columns: {missing}")

        has_terminal_col = "terminal" in reader.fieldnames
        grouped: Dict[str, Dict[str, Any]] = {}
        order: List[str] = []

        for line_no, row in enumerate(reader, start=2):
            if None in row and row[None]:
                raise ValidationError(f"Line {line_no} in '{csv_path}': unexpected extra column(s): {row[None]!r}.")
            for req_col in REQUIRED_CSV_COLUMNS:
                if row.get(req_col) is None:
                    raise ValidationError(f"Line {line_no} in '{csv_path}': truncated row (missing '{req_col}').")

            pid = row["point_id"].strip()
            if not pid:
                raise ValidationError(f"Line {line_no}: empty point_id.")

            range_id = row["range_id"].strip()
            if range_id not in DUT_34401A_DCV_SPECS:
                raise ValidationError(f"Line {line_no}: unknown range_id {range_id!r}.")
            r_spec = DUT_34401A_DCV_SPECS[range_id]

            p_type = row["point_type"].strip()
            if p_type not in ("DCV_GAIN", "ZERO_SHORT"):
                raise ValidationError(f"Line {line_no}: invalid point_type {p_type!r}.")

            nominal_v = _parse_float(row["nominal_v"], line_no, "nominal_v")
            ref_mode = row["ref_mode"].strip()
            ref_actual_str = row["ref_actual_v"].strip()

            if ref_mode == "CERT_PLUS_DRIFT":
                raise ValidationError(
                    f"Line {line_no}: ref_mode='CERT_PLUS_DRIFT' is not yet validated and is disabled in v1.0.0-rc.1. "
                    "Use 'SPEC_NOMINAL'."
                )

            if p_type == "DCV_GAIN" and ref_mode in SPEC_NOMINAL_MODES:
                # Under SPEC_NOMINAL, ref_actual_v must match nominal_v (blank defaults to nominal_v)
                if not ref_actual_str:
                    ref_actual_v = nominal_v
                else:
                    ref_actual_v = _parse_float(ref_actual_str, line_no, "ref_actual_v")
                    if abs(ref_actual_v - nominal_v) > 1e-12:
                        raise ValidationError(
                            f"Line {line_no}: under {ref_mode} (uncorrected use), ref_actual_v ({ref_actual_v} V) "
                            f"must equal nominal_v ({nominal_v} V). Corrected certificate mode is disabled in v1.0.0-rc.1."
                        )
            else:
                ref_actual_v = _parse_float(ref_actual_str, line_no, "ref_actual_v")

            if abs(nominal_v) > r_spec.max_input_v + 1e-12:
                raise ValidationError(
                    f"Line {line_no}: nominal_v={nominal_v} V exceeds 34401A {range_id} max ({r_spec.max_input_v} V)."
                )
            max_actual = 1000.05 if range_id == "1000V" else r_spec.max_input_v
            if abs(ref_actual_v) > max_actual + 1e-12:
                raise ValidationError(
                    f"Line {line_no}: ref_actual_v={ref_actual_v} V exceeds 34401A {range_id} max ({max_actual} V)."
                )

            forced_rng = (row.get("forced_5720a_range") or "").strip() or None
            cert_u_s = (row.get("cert_u_v") or "").strip()
            cert_k_s = (row.get("cert_k") or "").strip()
            drift_s = (row.get("drift_halfwidth_v") or "").strip()
            cert_u_v = _parse_float(cert_u_s, line_no, "cert_u_v") if cert_u_s else None
            cert_k = _parse_float(cert_k_s, line_no, "cert_k") if cert_k_s else None
            drift_v = _parse_float(drift_s, line_no, "drift_halfwidth_v") if drift_s else None

            if p_type == "ZERO_SHORT":
                if abs(nominal_v) != 0.0:
                    raise ValidationError(f"Line {line_no}: ZERO_SHORT must have nominal_v == 0.0 (got {nominal_v}).")
                if abs(ref_actual_v) != 0.0:
                    raise ValidationError(f"Line {line_no}: ZERO_SHORT must have ref_actual_v == 0.0 (got {ref_actual_v}).")
                if ref_mode != "COPPER_SHORT":
                    raise ValidationError(f"Line {line_no}: ZERO_SHORT must use ref_mode='COPPER_SHORT' (got {ref_mode!r}).")
            else:
                if abs(nominal_v) == 0.0 or abs(ref_actual_v) == 0.0:
                    raise ValidationError(f"Line {line_no}: DCV_GAIN cannot have 0 V nominal/ref_actual.")
                if (nominal_v > 0) != (ref_actual_v > 0):
                    raise ValidationError(f"Line {line_no}: polarity mismatch between nominal_v={nominal_v} and ref_actual_v={ref_actual_v}.")
                if abs(ref_actual_v - nominal_v) / abs(nominal_v) > 0.01:
                    raise ValidationError(f"Line {line_no}: ref_actual_v={ref_actual_v} V deviates >1% from nominal_v={nominal_v} V.")
                if ref_mode not in VALID_GAIN_REF_MODES:
                    raise ValidationError(f"Line {line_no}: invalid ref_mode {ref_mode!r} (allowed: {VALID_GAIN_REF_MODES}).")
                try:
                    select_5720a_dcv_range(ref_actual_v, forced_rng)
                except ValueError as exc:
                    raise ValidationError(f"Line {line_no}: {exc}") from exc


            try:
                r_idx = int(row["reading_index"].strip())
            except ValueError as exc:
                raise ValidationError(f"Line {line_no}, column 'reading_index': invalid integer {row['reading_index']!r}.") from exc
            if r_idx < 1:
                raise ValidationError(f"Line {line_no}, column 'reading_index': must be >= 1 (got {r_idx}).")

            reading_v = _parse_float(row["reading_v"], line_no, "reading_v")
            if abs(reading_v) >= 1e30:
                raise ValidationError(f"Line {line_no}: reading_v={reading_v} indicates instrument OVERLOAD (OVLD).")
            max_reading = 1005.0 if range_id == "1000V" else r_spec.max_input_v
            if abs(reading_v) > max_reading + 1e-12:
                raise ValidationError(f"Line {line_no}: reading_v={reading_v} V exceeds 34401A {range_id} max ({max_reading} V).")

            null_applied = _parse_bool(row["math_null_applied"], line_no, "math_null_applied")
            null_ref_str = row["math_null_ref_v"].strip()
            null_ref_v = _parse_float(null_ref_str, line_no, "math_null_ref_v") if null_ref_str else None

            if p_type == "ZERO_SHORT" and null_applied:
                raise ValidationError(f"Line {line_no}: ZERO_SHORT must be recorded with math_null_applied=False.")
            if p_type == "DCV_GAIN" and require_math_null_for_dcv:
                if not null_applied:
                    raise ValidationError(
                        f"Line {line_no}: DCV_GAIN requires math_null_applied=True "
                        "(or explicitly set require_math_null_for_dcv=false)."
                    )
                if null_ref_v is None:
                    raise ValidationError(f"Line {line_no}: DCV_GAIN with math_null_applied=True must record numeric math_null_ref_v.")

            if has_terminal_col:
                terminal_s = (row.get("terminal") or "").strip()
                if terminal_s not in ("Front", "Rear"):
                    raise ValidationError(
                        f"Line {line_no}: column 'terminal' must be 'Front' or 'Rear' (got {terminal_s!r})."
                    )
            else:
                terminal_s = None

            point_sig = (
                range_id, p_type, nominal_v, ref_actual_v, ref_mode,
                null_applied, null_ref_v, terminal_s, forced_rng, cert_u_v, cert_k, drift_v,
            )

            if pid not in grouped:
                order.append(pid)
                grouped[pid] = {
                    "point_id": pid, "range_id": range_id, "point_type": p_type,
                    "nominal_v": nominal_v, "ref_actual_v": ref_actual_v, "ref_mode": ref_mode,
                    "math_null_applied": null_applied, "math_null_ref_v": null_ref_v,
                    "terminal": terminal_s, "forced_5720a_range": forced_rng, "cert_u_v": cert_u_v,
                    "cert_k": cert_k, "drift_halfwidth_v": drift_v,
                    "signature": point_sig, "seen_indices": set(), "readings": [],
                }
            else:
                if grouped[pid]["signature"] != point_sig:
                    raise ValidationError(f"Line {line_no}: inconsistent point-level metadata for point_id={pid!r}.")

            g = grouped[pid]
            if r_idx in g["seen_indices"]:
                raise ValidationError(f"Line {line_no}: duplicate reading_index={r_idx} for point_id={pid!r}.")
            g["seen_indices"].add(r_idx)
            g["readings"].append((r_idx, reading_v))

    if not order:
        raise ValidationError(f"No data rows found in {csv_path}.")

    out: List[RawPointData] = []
    for pid in order:
        g = grouped[pid]
        vals = [v for _, v in sorted(g["readings"], key=lambda x: x[0])]
        if len(vals) < min_readings:
            raise ValidationError(
                f"Point {pid!r}: found {len(vals)} reading(s), minimum required is {min_readings} "
                "(set allow_low_n=true to allow 2 <= n < 10)."
            )
        if g["math_null_applied"] and g["math_null_ref_v"] is not None:
            z_lim = float(Decimal(DUT_34401A_DCV_SPECS[g["range_id"]].zero_limit_1y_v))
            if abs(g["math_null_ref_v"]) > z_lim and audit_warnings is not None:
                audit_warnings.append(
                    f"Point '{pid}': recorded math_null_ref_v={g['math_null_ref_v']:.3e} V exceeds "
                    f"{g['range_id']} 1-Year zero limit ({z_lim:.3e} V)."
                )
        out.append(RawPointData(
            point_id=g["point_id"], range_id=g["range_id"], point_type=g["point_type"],
            nominal_v=g["nominal_v"], ref_actual_v=g["ref_actual_v"], ref_mode=g["ref_mode"],
            readings_v=vals, math_null_applied=g["math_null_applied"], math_null_ref_v=g["math_null_ref_v"],
            terminal=g["terminal"], forced_5720a_range=g["forced_5720a_range"], cert_u_v=g["cert_u_v"],
            cert_k=g["cert_k"], drift_halfwidth_v=g["drift_halfwidth_v"],
        ))
    return out


# =============================================================================
# 4. Uncertainty calculation (Student-t + rectangular / triangular convolution)
# =============================================================================

def _continued_fraction_lentz(partial_numerator, rel_tol: float = 1e-15, max_terms: int = 20000) -> float:
    """
    Evaluate 1 + a_1/(1 + a_2/(1 + a_3/(1 + ...))) with a_j = partial_numerator(j)
    using the modified Lentz algorithm (Lentz 1976; Thompson & Barnett 1986).
    """
    tiny = 1e-300
    value, c_ratio, d_inv = 1.0, 1.0, 0.0
    for j in range(1, max_terms + 1):
        a_j = partial_numerator(j)
        d_inv = 1.0 + a_j * d_inv
        if abs(d_inv) < tiny:
            d_inv = tiny
        d_inv = 1.0 / d_inv
        c_ratio = 1.0 + a_j / c_ratio
        if abs(c_ratio) < tiny:
            c_ratio = tiny
        step = c_ratio * d_inv
        value *= step
        if abs(step - 1.0) <= rel_tol:
            return value
    raise ValueError(f"Continued fraction did not converge within {max_terms} terms.")


def _regularized_incomplete_beta(a: float, b: float, x: float) -> float:
    """
    Regularized incomplete beta function I_x(a, b) via the DLMF 8.17.22 continued fraction.
    Applies symmetry I_x(a, b) = 1 - I_{1-x}(b, a) when x > (a + 1)/(a + b + 2).
    """
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    swap = x > (a + 1.0) / (a + b + 2.0)
    if swap:
        a, b, x = b, a, 1.0 - x

    def d_coef(j: int) -> float:
        m, is_odd = divmod(j, 2)
        if is_odd:
            return -(a + m) * (a + b + m) * x / ((a + 2 * m) * (a + 2 * m + 1))
        return m * (b - m) * x / ((a + 2 * m - 1) * (a + 2 * m))

    log_prefactor = (
        a * math.log(x) + b * math.log1p(-x) - math.log(a)
        - (math.lgamma(a) + math.lgamma(b) - math.lgamma(a + b))
    )
    value = math.exp(log_prefactor) / _continued_fraction_lentz(d_coef)
    return 1.0 - value if swap else value


def _t_cdf_signed(z: float, df: float) -> float:
    """Signed Student-t CDF P(T <= z) for real df >= 1 (normal limit above 1e7)."""
    if math.isinf(df) or df >= 1e7:
        return 0.5 * (1.0 + math.erf(z / math.sqrt(2.0)))
    if z == 0.0:
        return 0.5
    x = df / (df + z * z)
    p_two = 1.0 - _regularized_incomplete_beta(0.5 * df, 0.5, x)
    return 0.5 + 0.5 * p_two if z > 0.0 else 0.5 - 0.5 * p_two


def _t_pdf(u: float, df: float) -> float:
    if math.isinf(df) or df >= 1e7:
        return math.exp(-0.5 * u * u) / math.sqrt(2.0 * math.pi) if abs(u) < 38.0 else 0.0
    log_c = math.lgamma(0.5 * (df + 1.0)) - math.lgamma(0.5 * df) - 0.5 * math.log(df * math.pi)
    log_term = log_c - 0.5 * (df + 1.0) * math.log1p((u * u) / df)
    return math.exp(log_term) if log_term > -700.0 else 0.0


def student_t_k_9545(nu_eff: float) -> float:
    """Student-t coverage factor k for p = 95.45% at continuous real nu_eff."""
    if math.isinf(nu_eff) or nu_eff >= 1e7:
        return 2.00
    df = max(1.0, float(nu_eff))
    lo, hi = 1.9, 25.0
    while (2.0 * _t_cdf_signed(hi, df) - 1.0) < TARGET_COVERAGE_PROB:
        hi *= 2.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if (2.0 * _t_cdf_signed(mid, df) - 1.0) < TARGET_COVERAGE_PROB:
            lo = mid
        else:
            hi = mid
    return round(0.5 * (lo + hi), 4)


def _t_antideriv_cdf(u: float, df: float) -> float:
    """Closed-form antiderivative of the Student-t CDF."""
    if math.isinf(df) or df >= 1e7:
        return u * _t_cdf_signed(u, df) + _t_pdf(u, df)
    if abs(df - 1.0) < 1e-12:
        return u * _t_cdf_signed(u, 1.0) - math.log1p(u * u) / (2.0 * math.pi)
    return u * _t_cdf_signed(u, df) + ((df + u * u) / (df - 1.0)) * _t_pdf(u, df)


def exact_t_rect_conv_k9545(rect_ratio: float, nu_other: float = float("inf")) -> float:
    """
    Coverage factor k (p = 95.45%) for X + Y where X ~ t(nu_other, scale=1)
    and Y ~ Uniform(-a, a) with std(Y) = rect_ratio (a = sqrt(3) * rect_ratio).
    Limits: 0 -> t_95.45(nu_other), inf -> 1.6532.
    """
    if math.isinf(rect_ratio) or rect_ratio > 1e6:
        return round(TARGET_COVERAGE_PROB * math.sqrt(3.0), 4)
    if rect_ratio <= 1e-4:
        return student_t_k_9545(nu_other)

    a = math.sqrt(3.0) * rect_ratio
    u_total = math.hypot(1.0, rect_ratio)
    df = max(1.0, float(nu_other)) if not math.isinf(nu_other) else float("inf")

    def prob_within(c: float) -> float:
        return (
            _t_antideriv_cdf(c + a, df)
            - _t_antideriv_cdf(c - a, df)
            - (_t_antideriv_cdf(-c + a, df) - _t_antideriv_cdf(-c - a, df))
        ) / (2.0 * a)

    lo = 1.4 * u_total
    hi = max(4.0 * u_total, 20.0 * u_total if (not math.isinf(df) and df < 5.0) else 4.0 * u_total)
    while prob_within(hi) < TARGET_COVERAGE_PROB:
        hi *= 2.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if prob_within(mid) < TARGET_COVERAGE_PROB:
            lo = mid
        else:
            hi = mid
    return round((0.5 * (lo + hi)) / u_total, 4)


def _tri_cdf(t: float, d: float) -> float:
    """CDF of symmetric Triangular(-d, d), the difference of two Uniform(-d/2, d/2) variables."""
    if t <= -d:
        return 0.0
    if t >= d:
        return 1.0
    if t <= 0.0:
        u = (t + d) / d
        return 0.5 * u * u
    u = (d - t) / d
    return 1.0 - 0.5 * u * u


def exact_t_tri_conv_k9545(tri_ratio: float, nu_other: float = float("inf")) -> float:
    """
    Coverage factor k (p = 95.45%) for X + Y where X ~ t(nu_other, scale=1)
    and Y ~ Triangular(-d, d) with std(Y) = tri_ratio (d = sqrt(6) * tri_ratio).
    Used when Math Null is active. Limits: 0 -> t_95.45(nu_other), inf -> 1.9270.
    """
    if math.isinf(tri_ratio) or tri_ratio > 1e6:
        return round(math.sqrt(6.0) * (1.0 - math.sqrt(1.0 - TARGET_COVERAGE_PROB)), 4)
    if tri_ratio <= 1e-4:
        return student_t_k_9545(nu_other)

    d = math.sqrt(6.0) * tri_ratio
    u_total = math.hypot(1.0, tri_ratio)
    df = max(1.0, float(nu_other)) if not math.isinf(nu_other) else float("inf")
    anchors = (-1000.0, -300.0, -100.0, -30.0, -10.0, -4.0, -1.5, 0.0, 1.5, 4.0, 10.0, 30.0, 100.0, 300.0, 1000.0)

    def prob_within(c: float) -> float:
        lo_x, hi_x = -c - d, c + d
        kinks = (-c, -c + d, c - d, c)
        pts = sorted({lo_x, hi_x} | {p for p in kinks + anchors if lo_x < p < hi_x})
        total = 0.0
        for i in range(len(pts) - 1):
            a_i, b_i = pts[i], pts[i + 1]
            if b_i - a_i < 1e-14:
                continue
            mid = 0.5 * (a_i + b_i)
            half = 0.5 * (b_i - a_i)
            sub = 0.0
            for xk, wk in zip(_GL12_NODES, _GL12_WEIGHTS):
                x = mid + half * xk
                sub += wk * _t_pdf(x, df) * (_tri_cdf(c - x, d) - _tri_cdf(-c - x, d))
            total += half * sub
        return total

    lo = 1.6 * u_total
    hi = max(4.0 * u_total, 20.0 * u_total if (not math.isinf(df) and df < 5.0) else 4.0 * u_total)
    while prob_within(hi) < TARGET_COVERAGE_PROB:
        hi *= 2.0
    for _ in range(55):
        mid = 0.5 * (lo + hi)
        if prob_within(mid) < TARGET_COVERAGE_PROB:
            lo = mid
        else:
            hi = mid
    return round((0.5 * (lo + hi)) / u_total, 4)


def round_uncertainty_2sig_up_decimal(val: float) -> Tuple[Decimal, Decimal]:
    """Round expanded uncertainty upward (ROUND_CEILING) to 2 significant digits."""
    if val <= 0.0:
        return Decimal("0"), Decimal("1e-9")
    d = Decimal(f"{val:.12g}")
    exp = d.adjusted()
    quant = Decimal(f"1e{exp - 1}")
    rounded = d.quantize(quant, rounding=ROUND_CEILING)
    if rounded.adjusted() > exp:
        quant = Decimal(f"1e{rounded.adjusted() - 1}")
        rounded = rounded.quantize(quant, rounding=ROUND_CEILING)
    return rounded, quant


def round_error_to_u_decimal(err_v: float, u_quant: Decimal) -> Decimal:
    """Round indication error E (ROUND_HALF_UP) to the decimal place of U_reported."""
    return Decimal(f"{err_v:.12g}").quantize(u_quant, rounding=ROUND_HALF_UP)


@dataclass
class UncertaintyBudgetResult:
    point_id: str
    range_id: str
    point_type: str
    nominal_v: float
    ref_actual_v: float
    actual_5720a_range: Optional[str]
    ref_source_desc: str
    n_readings: int
    mean_v: float
    std_dev_v: float
    error_raw_v: float
    error_reported_dec_v: Decimal
    u_a_v: float
    u_res_v: float
    u_null_res_v: float
    u_null_noise_v: float
    u_null_v: float
    u_ref_v: float
    u_emf_v: float
    u_c_v: float
    u_c_max_v: float
    overlap_diff_pct: float
    quant_shape: str                # "Rectangular" or "Triangular" (when Math Null active)
    quant_ratio: float              # u_quant / u_other
    nu_eff: float
    nu_other: float
    k_used: float
    k_branch: str
    expanded_u_raw_v: float
    expanded_u_reported_dec_v: Decimal
    u_quant_dec: Decimal
    flags: List[str] = field(default_factory=list)


def evaluate_point_uncertainty(
    pt: RawPointData,
    thermal_emf_halfwidth_v: float = 0.2e-6,
    zero_single_std_v: float = 0.0,
    zero_n_readings: int = 10,
    zero_span_v: Optional[float] = None,
) -> UncertaintyBudgetResult:
    """
    Evaluate measurement uncertainty for a single calibration point (p = 95.45%).

    When math_null_applied is True, u_null combines reading resolution (d/sqrt(12)) with
    u_null_noise: d/sqrt(6) (Type B, total u_null = d/2) for adjacent-code zero jumps
    (0 < zero_span_v <= d), s_0 (Type A, nu = n_0 - 1) when zero_span_v > d, and a floor
    of the gain-point std s. When s dominates, u_A and s come from the same n readings and
    enter Welch-Satterthwaite as a single term (u_A^2 + s^2)^2 / (n - 1).
    """
    dut_spec = DUT_34401A_DCV_SPECS[pt.range_id]
    n = len(pt.readings_v)

    if min(pt.readings_v) == max(pt.readings_v):
        mean_v = pt.readings_v[0]
        std_dev_v = 0.0
    else:
        mean_v = math.fsum(pt.readings_v) / n
        var = math.fsum((x - mean_v) ** 2 for x in pt.readings_v) / (n - 1)
        std_dev_v = math.sqrt(max(0.0, var))

    error_raw_v = mean_v - pt.ref_actual_v

    flags: List[str] = []
    if n < 10:
        flags.append(f"INFO_LOW_N(n={n}<10)")

    # Standard uncertainty components
    u_a_v = std_dev_v / math.sqrt(n)
    u_res_v = dut_spec.resolution_v / math.sqrt(12.0)
    u_emf_v = thermal_emf_halfwidth_v / math.sqrt(3.0)

    null_noise_is_type_a = False
    null_noise_from_gain = False
    if pt.point_type == "ZERO_SHORT":
        u_ref_v = 0.0
        actual_5720a_range = None
        ref_source_desc = "4-Wire Low-Thermal Copper Short"
        u_null_res_v = 0.0
        u_null_noise_v = 0.0
    else:
        u_ref_v, actual_5720a_range, ref_source_desc = calc_5720a_std_uncertainty_v(
            applied_v=pt.ref_actual_v,
            mode=pt.ref_mode,
            forced_range_id=pt.forced_5720a_range,
            cert_u_v=pt.cert_u_v,
            cert_k=pt.cert_k,
            drift_halfwidth_v=pt.drift_halfwidth_v,
        )
        if pt.math_null_applied:
            u_null_res_v = u_res_v
            if zero_span_v is not None and 0.0 < zero_span_v <= dut_spec.resolution_v * (1.0 + 1e-9):
                # Adjacent-code boundary jump: u_null_total = d/2 (Type B, valid when noise << d)
                u_null_noise_v = dut_spec.resolution_v / math.sqrt(6.0)
                null_noise_is_type_a = False
                flags.append(
                    f"INFO_NULL_ADJACENT_CODE(span={zero_span_v / dut_spec.resolution_v:.2f}d,u_null=d/2_TypeB)"
                )
            else:
                u_null_noise_v = max(0.0, float(zero_single_std_v))
                null_noise_is_type_a = (u_null_noise_v > 0.0)
            # Use gain-point single-reading std as a floor in case 10 zero readings appeared still
            # or adjacent-code under moderate noise. Since s is estimated from the same n readings
            # as u_A, it carries nu = n - 1 (GUM E.4.3, G.4.2 Eq. (G.3)).
            if std_dev_v > u_null_noise_v:
                u_null_noise_v = std_dev_v
                null_noise_is_type_a = False
                null_noise_from_gain = True
                flags.append(f"INFO_NULL_NOISE_GAIN_FLOOR(s={std_dev_v / dut_spec.resolution_v:.2f}d,TypeA_nu={n - 1})")
        else:
            u_null_res_v = 0.0
            u_null_noise_v = 0.0

    u_null_v = math.hypot(u_null_res_v, u_null_noise_v)
    u_c_v = math.sqrt(
        u_ref_v ** 2 + u_a_v ** 2 + u_res_v ** 2
        + u_null_res_v ** 2 + u_null_noise_v ** 2 + u_emf_v ** 2
    )

    # Quality flags (stability and RSS-vs-Max overlap check)
    if u_a_v > u_res_v:
        flags.append("WARN_STABILITY(u_A>u_res)")

    u_c_max_v = math.sqrt(
        u_ref_v ** 2 + max(u_a_v, u_res_v) ** 2
        + u_null_res_v ** 2 + u_null_noise_v ** 2 + u_emf_v ** 2
    )
    overlap_diff_pct = ((u_c_v - u_c_max_v) / u_c_max_v) * 100.0 if u_c_max_v > 0 else 0.0
    if overlap_diff_pct >= 5.0:
        flags.append(f"WARN_OVERLAP_REVIEW(delta={overlap_diff_pct:.1f}%>=5%)")

    # Effective degrees of freedom (continuous Welch-Satterthwaite, GUM G.4.1 Note 1)
    u_other_v = math.sqrt(u_ref_v ** 2 + u_a_v ** 2 + u_null_noise_v ** 2 + u_emf_v ** 2)
    denom_dof = 0.0
    if null_noise_from_gain:
        # u_A and the floor s share one sample variance s^2: merge into one W-S term (nu = n - 1)
        denom_dof += (u_a_v ** 2 + u_null_noise_v ** 2) ** 2 / (n - 1)
    else:
        if u_a_v > 0.0:
            denom_dof += (u_a_v ** 4) / (n - 1)
        if u_null_noise_v > 0.0 and null_noise_is_type_a:
            denom_dof += (u_null_noise_v ** 4) / max(1, zero_n_readings - 1)

    nu_eff = float("inf") if denom_dof <= 0.0 else (u_c_v ** 4) / denom_dof
    nu_other = float("inf") if denom_dof <= 0.0 else (u_other_v ** 4) / denom_dof

    # Coverage factor k via continuous Student-t + rectangular/triangular convolution
    if pt.math_null_applied and pt.point_type == "DCV_GAIN":
        quant_shape = "Triangular"
        u_quant_v = math.sqrt(2.0) * u_res_v
        quant_ratio = (u_quant_v / u_other_v) if u_other_v > 0 else float("inf")
        k_used = exact_t_tri_conv_k9545(quant_ratio, nu_other)
        k_branch = "Continuous_t_Tri_Conv"
    else:
        quant_shape = "Rectangular"
        u_quant_v = u_res_v
        quant_ratio = (u_quant_v / u_other_v) if u_other_v > 0 else float("inf")
        k_used = exact_t_rect_conv_k9545(quant_ratio, nu_other)
        k_branch = "Continuous_t_Rect_Conv"

    if quant_ratio >= 1.5:
        flags.append(f"INFO_QUANT_SIGNIFICANT({quant_shape},ratio={quant_ratio:.2f},k={k_used:.4f})")

    expanded_u_raw_v = k_used * u_c_v
    u_rep_dec, u_quant_dec = round_uncertainty_2sig_up_decimal(expanded_u_raw_v)
    err_rep_dec = round_error_to_u_decimal(error_raw_v, u_quant_dec)

    return UncertaintyBudgetResult(
        point_id=pt.point_id, range_id=pt.range_id, point_type=pt.point_type,
        nominal_v=pt.nominal_v, ref_actual_v=pt.ref_actual_v,
        actual_5720a_range=actual_5720a_range, ref_source_desc=ref_source_desc,
        n_readings=n, mean_v=mean_v, std_dev_v=std_dev_v,
        error_raw_v=error_raw_v, error_reported_dec_v=err_rep_dec,
        u_a_v=u_a_v, u_res_v=u_res_v, u_null_res_v=u_null_res_v,
        u_null_noise_v=u_null_noise_v, u_null_v=u_null_v,
        u_ref_v=u_ref_v, u_emf_v=u_emf_v,
        u_c_v=u_c_v, u_c_max_v=u_c_max_v, overlap_diff_pct=overlap_diff_pct,
        quant_shape=quant_shape, quant_ratio=quant_ratio,
        nu_eff=nu_eff, nu_other=nu_other, k_used=k_used, k_branch=k_branch,
        expanded_u_raw_v=expanded_u_raw_v,
        expanded_u_reported_dec_v=u_rep_dec,
        u_quant_dec=u_quant_dec,
        flags=flags,
    )


# =============================================================================
# 5. Conformity assessment (ILAC-G8)
# =============================================================================

@dataclass
class ConformityResult:
    point_id: str
    spec_basis: str
    tolerance_limit_dec_v: Decimal
    u_used_for_decision_dec_v: Decimal
    tur: float
    decision_rule: str
    guard_band_dec_v: Decimal
    acceptance_limit_dec_v: Decimal
    verdict: str
    adjustment_advisory: str
    tur_warning: bool


def evaluate_point_conformity(
    unc: UncertaintyBudgetResult,
    spec_basis: str,
    calibration_phase: str,
    temp_status: str,
    decision_rule: str = "NON_BINARY_GUARD_BAND",
    guard_band_factor_r: float = 1.0,
    simple_acceptance_low_tur_action: str = "not_evaluable",
) -> ConformityResult:
    """
    Evaluate point conformity in Decimal against TL(nominal_v) using reported E_rep and U_rep.
    For SIMPLE_ACCEPTANCE, |E_rep| > TL is evaluated as Fail before applying the TUR <= 3 rule.
    """
    if not math.isfinite(guard_band_factor_r) or guard_band_factor_r < 0.0:
        raise ValueError(f"guard_band_factor_r must be finite and >= 0 (got {guard_band_factor_r!r}).")

    is_zero = unc.point_type == "ZERO_SHORT"
    tl_dec = get_dut_tolerance_decimal_v(unc.range_id, unc.nominal_v, spec_basis, is_zero_point=is_zero)
    tl_1y_dec = get_dut_tolerance_decimal_v(unc.range_id, unc.nominal_v, "1_Year", is_zero_point=is_zero)

    u_rep_dec = unc.expanded_u_reported_dec_v
    abs_err_dec = abs(unc.error_reported_dec_v)
    r_dec = Decimal(f"{guard_band_factor_r:.12g}")

    tur = float(tl_dec / u_rep_dec) if u_rep_dec > 0 else float("inf")
    tur_warning = tur < 4.0

    if decision_rule == "NONE":
        w_dec, al_dec, verdict = Decimal("0"), tl_dec, "Not Requested"
    elif temp_status == "OUT_OF_CONTROL_WINDOW":
        w_dec = r_dec * u_rep_dec
        al_dec = tl_dec - w_dec
        verdict = "Not Evaluable (Temp Out of Window)"
    elif decision_rule == "SIMPLE_ACCEPTANCE":
        w_dec, al_dec = Decimal("0"), tl_dec
        # Evaluate out-of-tolerance Fail before checking TUR <= 3
        if abs_err_dec > al_dec:
            verdict = "Fail"
        elif tur <= 3.0:
            if simple_acceptance_low_tur_action == "not_evaluable":
                verdict = "Not Evaluable (TUR<=3)"
            elif simple_acceptance_low_tur_action == "fail":
                verdict = "Fail"
            else:
                verdict = "Pass"
        else:
            verdict = "Pass"
    elif decision_rule == "BINARY_GUARD_BAND":
        w_dec = r_dec * u_rep_dec
        al_dec = tl_dec - w_dec
        if abs_err_dec > tl_dec:
            verdict = "Fail"
        elif al_dec <= Decimal("0"):
            verdict = "Not Evaluable (AL<=0)"
        else:
            verdict = "Pass" if abs_err_dec <= al_dec else "Fail"
    elif decision_rule == "BINARY_GLOBAL_2PCT":
        if u_rep_dec >= tl_dec:
            w_dec, al_dec, verdict = u_rep_dec, Decimal("0"), "Fail"
        else:
            al_dec = (tl_dec * tl_dec - u_rep_dec * u_rep_dec).sqrt()
            w_dec = tl_dec - al_dec
            verdict = "Pass" if abs_err_dec <= al_dec else "Fail"
    elif decision_rule == "NON_BINARY_GUARD_BAND":
        w_dec = r_dec * u_rep_dec
        al_dec = tl_dec - w_dec
        if abs_err_dec <= al_dec:
            verdict = "Pass"
        elif abs_err_dec <= tl_dec:
            verdict = "Conditional Pass"
        elif abs_err_dec <= tl_dec + w_dec:
            verdict = "Conditional Fail"
        else:
            verdict = "Fail"
    else:
        raise ValueError(f"Unknown ILAC-G8 decision_rule: {decision_rule!r}")

    if temp_status == "OUT_OF_CONTROL_WINDOW":
        adj_advisory = "N/A (Temp Out of Window)"
    elif calibration_phase == "As-Found":
        if verdict in ("Fail", "Conditional Fail"):
            adj_advisory = "Recommend Adjustment (Out of Tolerance)"
        elif abs_err_dec > Decimal("0.50") * tl_1y_dec:
            adj_advisory = "Recommend Adjustment (>50% 1y Spec)"
        else:
            adj_advisory = "No Adjustment Needed (<=50% 1y Spec)"
    else:
        adj_advisory = "N/A (Post-Adjustment)"

    return ConformityResult(
        unc.point_id, spec_basis, tl_dec, u_rep_dec, tur,
        decision_rule, w_dec, al_dec, verdict, adj_advisory, tur_warning,
    )


def summarize_overall_verdict(results: List[ConformityResult]) -> str:
    """Aggregate verdicts by severity: FAIL > CONDITIONAL FAIL > NOT EVALUABLE > CONDITIONAL PASS > PASS."""
    verdicts = [r.verdict for r in results]
    if all(v == "Not Requested" for v in verdicts):
        return "NOT REQUESTED"
    if any(v == "Fail" for v in verdicts):
        return "FAIL"
    if any(v == "Conditional Fail" for v in verdicts):
        return "CONDITIONAL FAIL"
    if any(v.startswith("Not Evaluable") for v in verdicts):
        return "NOT EVALUABLE"
    if any(v == "Conditional Pass" for v in verdicts):
        return "CONDITIONAL PASS"
    return "PASS"


# =============================================================================
# 6. Report writers (CSV, JSON, plain text)
# =============================================================================

def _safe_json_num(x: float) -> Any:
    if isinstance(x, float) and (math.isinf(x) or math.isnan(x)):
        return "Infinity" if math.isinf(x) else "NaN"
    return x


def _dec_places_for_unit(u_quant_v: Decimal, scale: Decimal) -> int:
    q_scaled = (u_quant_v * scale).normalize()
    exp = q_scaled.as_tuple().exponent
    return max(0, -exp) if isinstance(exp, int) else 2


def _fmt_matched_err_and_u(err_dec_v: Decimal, u_dec_v: Decimal, u_quant_v: Decimal, range_id: str) -> Tuple[str, str]:
    scale, unit = (Decimal("1e3"), "mV") if range_id == "1000V" else (Decimal("1e6"), "uV")
    dp = _dec_places_for_unit(u_quant_v, scale)
    err_s = f"{float(err_dec_v * scale):+.{dp}f} {unit}"
    u_s = f"{float(u_dec_v * scale):.{dp}f} {unit}"
    return err_s, u_s


def _fmt_tl_dec(tl_dec_v: Decimal, range_id: str) -> str:
    return f"{float(tl_dec_v * Decimal('1e3')):.4f} mV" if range_id == "1000V" else f"{float(tl_dec_v * Decimal('1e6')):.2f} uV"


def _fmt_dut_mean(mean_v: float, range_id: str) -> str:
    dp_map = {"100mV": 8, "1V": 7, "10V": 6, "100V": 5, "1000V": 4}
    return f"{mean_v:.{dp_map[range_id]}f}"


def _check_overwrite_protection(paths: List[str], force: bool, label: str) -> None:
    if force:
        return
    existing = [p for p in paths if os.path.exists(p)]
    if existing:
        raise ValidationError(
            f"Refusing to overwrite existing {label} file(s): {existing}. "
            "Pass --force or choose a new output directory."
        )


def export_reports(
    output_dir: str,
    meta_check: MetadataCheckResult,
    dcv_pairs: List[Tuple[UncertaintyBudgetResult, ConformityResult]],
    zero_pairs: List[Tuple[UncertaintyBudgetResult, ConformityResult]],
    input_hashes: Dict[str, str],
    force: bool = False,
) -> Dict[str, str]:
    csv_path = os.path.join(output_dir, "calibration_results.csv")
    json_path = os.path.join(output_dir, "calibration_report.json")
    txt_path = os.path.join(output_dir, "calibration_summary.txt")
    _check_overwrite_protection([csv_path, json_path, txt_path], force=force, label="report")

    os.makedirs(output_dir, exist_ok=True)
    all_pairs = list(zero_pairs) + list(dcv_pairs)
    overall = summarize_overall_verdict([c for _, c in all_pairs])
    zero_v = summarize_overall_verdict([c for _, c in zero_pairs]) if zero_pairs else "N/A"
    dcv_v = summarize_overall_verdict([c for _, c in dcv_pairs]) if dcv_pairs else "N/A"

    if meta_check.temp_status == "OUT_OF_CONTROL_WINDOW":
        adj_summary = "N/A (Temp Out of Window)"
        any_adj: Optional[bool] = None
    elif meta_check.metadata.get("calibration_phase") == "As-Found":
        any_adj = any(c.adjustment_advisory.startswith("Recommend") for _, c in all_pairs)
        adj_summary = "RECOMMEND ADJUSTMENT" if any_adj else "NO ADJUSTMENT NEEDED"
    else:
        any_adj = False
        adj_summary = "N/A (Post-Adjustment)"

    fieldnames = [
        "section", "point_id", "range_id", "point_type", "nominal_v", "ref_actual_v",
        "actual_5720a_range", "n_readings", "mean_v", "error_raw_v", "error_reported_v",
        "u_a_v", "u_res_v", "u_null_res_v", "u_null_noise_v", "u_null_v",
        "u_ref_v", "u_emf_v", "u_c_v", "overlap_diff_pct",
        "quant_shape", "quant_ratio", "nu_eff", "nu_other", "k_used", "k_branch",
        "expanded_u_raw_v", "expanded_u_reported_v", "spec_basis", "tolerance_limit_v",
        "acceptance_limit_v", "tur", "decision_rule", "verdict", "adjustment_advisory", "flags",
    ]

    rows = []
    for section, pairs in (("ZERO_VERIFICATION", zero_pairs), ("DCV_CALIBRATION", dcv_pairs)):
        for unc, conf in pairs:
            rows.append({
                "section": section,
                "point_id": unc.point_id,
                "range_id": unc.range_id,
                "point_type": unc.point_type,
                "nominal_v": unc.nominal_v,
                "ref_actual_v": unc.ref_actual_v,
                "actual_5720a_range": unc.actual_5720a_range or "COPPER_SHORT",
                "n_readings": unc.n_readings,
                "mean_v": unc.mean_v,
                "error_raw_v": unc.error_raw_v,
                "error_reported_v": float(unc.error_reported_dec_v),
                "u_a_v": unc.u_a_v,
                "u_res_v": unc.u_res_v,
                "u_null_res_v": unc.u_null_res_v,
                "u_null_noise_v": unc.u_null_noise_v,
                "u_null_v": unc.u_null_v,
                "u_ref_v": unc.u_ref_v,
                "u_emf_v": unc.u_emf_v,
                "u_c_v": unc.u_c_v,
                "overlap_diff_pct": round(unc.overlap_diff_pct, 3),
                "quant_shape": unc.quant_shape,
                "quant_ratio": _safe_json_num(round(unc.quant_ratio, 4) if not math.isinf(unc.quant_ratio) else unc.quant_ratio),
                "nu_eff": _safe_json_num(round(unc.nu_eff, 2) if not math.isinf(unc.nu_eff) else unc.nu_eff),
                "nu_other": _safe_json_num(round(unc.nu_other, 2) if not math.isinf(unc.nu_other) else unc.nu_other),
                "k_used": unc.k_used,
                "k_branch": unc.k_branch,
                "expanded_u_raw_v": unc.expanded_u_raw_v,
                "expanded_u_reported_v": float(unc.expanded_u_reported_dec_v),
                "spec_basis": conf.spec_basis,
                "tolerance_limit_v": float(conf.tolerance_limit_dec_v),
                "acceptance_limit_v": float(conf.acceptance_limit_dec_v),
                "tur": _safe_json_num(round(conf.tur, 2) if not math.isinf(conf.tur) else conf.tur),
                "decision_rule": conf.decision_rule,
                "verdict": conf.verdict,
                "adjustment_advisory": conf.adjustment_advisory,
                "flags": "; ".join(unc.flags + (["WARN_TUR<4"] if conf.tur_warning else [])),
            })

    with open(csv_path, "w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    ref_policy_stmt = (
        f"Fluke 5720A verified within manufacturer specifications (ISO/IEC 17025 §6.4.4 record: "
        f"{meta_check.spec_conformity_record_id}) and used uncorrected (ref_actual_v = nominal_v); "
        "potential output bias, drift, and linearity errors are accounted for via 5720A 1-Year 95% Absolute Specifications."
    )

    report_obj = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "versions": {
            "software_version": SOFTWARE_VERSION,
            "dut_spec_version": DUT_SPEC_VERSION,
            "ref_spec_version": REF_SPEC_VERSION,
            "point_plan_version": POINT_PLAN_VERSION,
        },
        "input_file_sha256": input_hashes,
        "run_metadata": meta_check.metadata,
        "evaluation_summary": {
            "calibration_phase": meta_check.metadata.get("calibration_phase"),
            "terminal": meta_check.terminal,
            "reference_mode": meta_check.reference_mode,
            "spec_conformity_confirmed": True,
            "spec_conformity_record_id": meta_check.spec_conformity_record_id,
            "reference_policy": ref_policy_stmt,
            "spec_basis": meta_check.spec_basis,
            "temp_status": meta_check.temp_status,
            "coverage_probability": "approximately 95% (95.45% unified continuous t + Rect/Tri convolution; GUM G.4.1 Note 1)",
            "rounding_policy": "TL from nominal_v; U rounded UP (ROUND_CEILING) to 2 sig figs; E matched to U decimal place (GUM 7.2.6); exact Decimal ILAC-G8",
            "decision_rule_risk_type": meta_check.risk_type,
            "statistical_assumption": meta_check.statistical_assumption,
            "zero_points_count": len(zero_pairs),
            "dcv_points_count": len(dcv_pairs),
            "total_unique_points": len(all_pairs),
            "zero_verification_verdict": zero_v,
            "dcv_calibration_verdict": dcv_v,
            "overall_phase_verdict": overall,
            "adjustment_recommended": any_adj,
            "adjustment_summary": adj_summary,
            "metadata_warnings": meta_check.warnings,
        },
        "results": rows,
    }
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(report_obj, f, indent=2, ensure_ascii=False)

    meta = meta_check.metadata
    env = meta.get("environment", {})
    dut_info = meta.get("dut_info", {})
    std_info = meta.get("reference_standard", {})
    lines = [
        "=" * 136,
        f"KEYSIGHT 34401A DC VOLTAGE CALIBRATION REPORT (FLUKE 5720A REFERENCE)  [v{SOFTWARE_VERSION}]",
        "=" * 136,
        f"Run ID            : {meta.get('run_id')}  |  Date: {meta.get('calibration_date')}  |  Phase: {meta.get('calibration_phase')}",
        f"Personnel         : Operator={meta.get('operator', 'N/A')}  |  Verifier={meta.get('verifier', 'Pending Verification')}",
        f"DUT               : {dut_info.get('model')} (S/N: {dut_info.get('serial_number')}, Terminal: {meta_check.terminal})",
        f"Reference Std     : {std_info.get('model')} (Cert: {std_info.get('cert_id')}, Cal: {std_info.get('cert_cal_date')}, Due: {std_info.get('cert_due_date')}, Mode: {meta_check.reference_mode}, ConfRec: {meta_check.spec_conformity_record_id})",
        f"Environment       : Lab={env.get('lab_temp_c')} degC, Std t_cal={env.get('std_tcal_c')} degC, RH={env.get('rel_humidity_pct')}% [{meta_check.temp_status}]",
        f"Spec Basis        : {meta_check.spec_basis}  |  Decision Rule: {meta_check.decision_rule_id} (r={meta_check.guard_band_factor_r}, risk={meta_check.risk_type})",
        f"Uncertainty Stmt  : Expanded U = k * u_c corresponds to approx. 95% coverage (95.45% continuous t + Rect/Tri convolution; GUM G.4.1 Note 1).",
        f"Rounding Policy   : TL from nominal_v; U rounded UP (2 sig figs); E matched to U decimal place (GUM 7.2.6); ILAC-G8 in exact Decimal.",
        f"Overall Verdict   : {overall}  (Zero Verification [{len(zero_pairs)}]: {zero_v} | DCV [{len(dcv_pairs)}]: {dcv_v} | Total: {len(all_pairs)})",
        f"Internal Advisory : {adj_summary} (CG-15 §3.3.4; internal lab guidance only, not a certificate opinion/interpretation per ISO 17025 §7.8.7)",
    ]
    if meta_check.warnings:
        lines.append("Audit Warnings    : " + " | ".join(meta_check.warnings))
    lines.append("-" * 136)
    lines.append(
        f"{'Point ID':<21} {'Rng':<6} {'Ref(V)':>10} {'DUT Mean(V)':>13} {'5720A':<6} "
        f"{'E_rep':>11} {'U_rep':>10} {'k':>6} {'TL':>11} {'TUR':>6} {'Verdict':<16} {'Flags'}"
    )
    lines.append("-" * 136)

    for title, pairs in (
        (f"[Zero Offset Verification - 4-Wire Copper Short, Math Null OFF, Terminal: {meta_check.terminal}]", zero_pairs),
        (f"[DCV Calibration Points ({len(dcv_pairs)} pts), Terminal: {meta_check.terminal}]", dcv_pairs),
    ):
        if not pairs:
            continue
        lines.append(title)
        for unc, conf in pairs:
            err_s, u_s = _fmt_matched_err_and_u(unc.error_reported_dec_v, unc.expanded_u_reported_dec_v, unc.u_quant_dec, unc.range_id)
            flag_str = ";".join(unc.flags + (["TUR<4"] if conf.tur_warning else []))
            mark = " <-- FAIL!" if conf.verdict in ("Fail", "Conditional Fail") else ""
            tur_s = f"{conf.tur:6.1f}" if not math.isinf(conf.tur) else "   inf"
            lines.append(
                f"{unc.point_id:<21} {unc.range_id:<6} {unc.ref_actual_v:10.4f} {_fmt_dut_mean(unc.mean_v, unc.range_id):>13} "
                f"{(unc.actual_5720a_range or 'SHORT'):<6} {err_s:>11} {u_s:>10} {unc.k_used:6.2f} "
                f"{_fmt_tl_dec(conf.tolerance_limit_dec_v, unc.range_id):>11} {tur_s} {conf.verdict:<16} {flag_str}{mark}"
            )
    lines.append("=" * 136)

    with open(txt_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")

    return {"csv": csv_path, "json": json_path, "txt": txt_path}


# =============================================================================
# 7. Calibration pipeline and demo data generator
# =============================================================================

def _validate_plan_and_cross_checks(
    zero_points: List[RawPointData],
    dcv_points: List[RawPointData],
    has_zeros_file: bool,
    meta_check: MetadataCheckResult,
) -> Dict[str, Tuple[float, int, float]]:
    """
    Cross-check zero verification, terminal consistency, reference mode, 5720A cal age,
    Math Null zero coverage, and plan completeness. Returns {range_id: (s_0, n_0, span_v)}.
    """
    verified_zero_ranges: Set[str] = set()
    zero_stats_by_range: Dict[str, Tuple[float, int, float]] = {}
    expected_terminal = meta_check.terminal

    def _compute_single_std(vals: List[float]) -> Tuple[float, int, float]:
        n = len(vals)
        span = max(vals) - min(vals)
        if span == 0.0:
            return 0.0, n, 0.0
        m = math.fsum(vals) / n
        s0 = math.sqrt(max(0.0, math.fsum((x - m) ** 2 for x in vals) / (n - 1)))
        return s0, n, span

    if has_zeros_file:
        for zpt in zero_points:
            if zpt.point_type != "ZERO_SHORT":
                raise ValidationError(
                    f"zero_verification.csv contains non-ZERO_SHORT point '{zpt.point_id}' ({zpt.point_type})."
                )
            # Enforce terminal consistency on zero file
            if zpt.terminal is not None and zpt.terminal != expected_terminal:
                raise ValidationError(
                    f"Terminal mismatch on '{zpt.point_id}' in zero_verification.csv: "
                    f"got {zpt.terminal!r}, but dut_info.terminal is {expected_terminal!r}."
                )
            if zpt.range_id in verified_zero_ranges:
                raise ValidationError(
                    f"Duplicate ZERO_SHORT range '{zpt.range_id}' in zero_verification.csv (point '{zpt.point_id}')."
                )
            verified_zero_ranges.add(zpt.range_id)
            zero_stats_by_range[zpt.range_id] = _compute_single_std(zpt.readings_v)

        if not meta_check.allow_partial_plan:
            missing_z = [r for r in ALL_DUT_RANGES if r not in verified_zero_ranges]
            if missing_z:
                raise ValidationError(
                    f"zero_verification.csv is incomplete; missing range(s): {missing_z} "
                    "(or set allow_partial_plan=true)."
                )

    seen_dcv_keys: Set[Tuple[str, float]] = set()
    standalone_zero_ranges: Set[str] = set()
    uses_5720a_1y_spec = False

    for pt in dcv_points:
        # Enforce terminal consistency on raw readings file
        if pt.terminal is not None and pt.terminal != expected_terminal:
            raise ValidationError(
                f"Terminal mismatch on '{pt.point_id}' in raw_readings.csv: "
                f"got {pt.terminal!r}, but dut_info.terminal is {expected_terminal!r}."
            )

        if pt.point_type == "ZERO_SHORT":
            if pt.range_id in verified_zero_ranges:
                raise ValidationError(
                    f"Duplicate ZERO_SHORT point '{pt.point_id}' ({pt.range_id}) in raw_readings.csv "
                    "while already present in zero_verification.csv."
                )
            standalone_zero_ranges.add(pt.range_id)
            zero_stats_by_range[pt.range_id] = _compute_single_std(pt.readings_v)
        else:
            if meta_check.reference_mode == "SPEC_NOMINAL" and pt.ref_mode not in SPEC_NOMINAL_MODES:
                raise ValidationError(
                    f"Point '{pt.point_id}' uses ref_mode={pt.ref_mode!r}, conflicting with metadata "
                    "reference_mode='SPEC_NOMINAL'."
                )

            if pt.ref_mode in SPEC_NOMINAL_MODES:
                uses_5720a_1y_spec = True

        key = (pt.range_id, round(pt.nominal_v, 9))
        if key in seen_dcv_keys:
            raise ValidationError(f"Duplicate calibration point ({pt.range_id}, {pt.nominal_v} V) in raw_readings.csv.")
        seen_dcv_keys.add(key)

    if uses_5720a_1y_spec and meta_check.cert_cal_age_days is not None and meta_check.cert_cal_age_days > 366:
        raise ValidationError(
            f"Fluke 5720A was calibrated {meta_check.cert_cal_age_days} days ago (> 366 days); "
            "5720A 1-Year absolute specifications (SPEC_NOMINAL) are no longer valid."
        )

    all_verified_zeros = verified_zero_ranges | standalone_zero_ranges
    for pt in dcv_points:
        if pt.point_type == "DCV_GAIN" and pt.math_null_applied and pt.range_id not in all_verified_zeros:
            raise ValidationError(
                f"Point '{pt.point_id}' ({pt.range_id}) uses math_null_applied=True, but range {pt.range_id} "
                "has no raw Zero Offset Verification (Math Null OFF). Provide --zeros covering all ranges, "
                "or verify without Math Null (math_null_applied=False)."
            )

    if not meta_check.allow_partial_plan:
        expected_plan = build_32pt_dcv_plan(include_100mv_zero=(not has_zeros_file))
        expected_keys = {(p.range_id, round(p.nominal_v, 9)) for p in expected_plan}
        missing_pts = sorted(expected_keys - seen_dcv_keys)
        if missing_pts:
            raise ValidationError(
                f"raw_readings.csv is missing {len(missing_pts)} required point(s): "
                f"{missing_pts[:5]}{'...' if len(missing_pts) > 5 else ''} (or set allow_partial_plan=true)."
            )

    return zero_stats_by_range


def run_calibration_pipeline(
    meta_path: str,
    readings_csv_path: str,
    output_dir: str,
    zeros_csv_path: Optional[str] = None,
    force: bool = False,
) -> Dict[str, Any]:
    meta_check = load_and_validate_metadata(meta_path)
    if meta_check.errors:
        raise ValidationError("Metadata validation failed:\n  - " + "\n  - ".join(meta_check.errors))

    meta = meta_check.metadata
    phase = meta["calibration_phase"]
    hashes = {"run_metadata": _sha256_file(meta_path), "raw_readings": _sha256_file(readings_csv_path)}

    zero_points: List[RawPointData] = []
    if zeros_csv_path:
        hashes["zero_verification"] = _sha256_file(zeros_csv_path)
        zero_points = load_and_validate_readings_csv(
            zeros_csv_path,
            min_readings=meta_check.min_readings,
            require_math_null_for_dcv=meta_check.require_math_null_for_dcv,
            audit_warnings=meta_check.warnings,
        )

    dcv_points = load_and_validate_readings_csv(
        readings_csv_path,
        min_readings=meta_check.min_readings,
        require_math_null_for_dcv=meta_check.require_math_null_for_dcv,
        audit_warnings=meta_check.warnings,
    )

    zero_stats_by_range = _validate_plan_and_cross_checks(zero_points, dcv_points, bool(zeros_csv_path), meta_check)

    zero_pairs: List[Tuple[UncertaintyBudgetResult, ConformityResult]] = []
    for zpt in zero_points:
        unc = evaluate_point_uncertainty(zpt, thermal_emf_halfwidth_v=meta_check.thermal_emf_halfwidth_v)
        conf = evaluate_point_conformity(
            unc, meta_check.spec_basis, phase, meta_check.temp_status,
            meta_check.decision_rule_id, meta_check.guard_band_factor_r,
            meta_check.simple_acceptance_low_tur_action,
        )
        zero_pairs.append((unc, conf))

    dcv_pairs: List[Tuple[UncertaintyBudgetResult, ConformityResult]] = []
    for pt in dcv_points:
        s_0, n_0, z_span = zero_stats_by_range.get(pt.range_id, (0.0, 10, 0.0))
        unc = evaluate_point_uncertainty(
            pt,
            thermal_emf_halfwidth_v=meta_check.thermal_emf_halfwidth_v,
            zero_single_std_v=s_0,
            zero_n_readings=n_0,
            zero_span_v=z_span,
        )
        conf = evaluate_point_conformity(
            unc, meta_check.spec_basis, phase, meta_check.temp_status,
            meta_check.decision_rule_id, meta_check.guard_band_factor_r,
            meta_check.simple_acceptance_low_tur_action,
        )
        dcv_pairs.append((unc, conf))

    out_files = export_reports(output_dir, meta_check, dcv_pairs, zero_pairs, hashes, force=force)
    overall = summarize_overall_verdict([c for _, c in (zero_pairs + dcv_pairs)])
    return {
        "overall_verdict": overall,
        "output_files": out_files,
        "zero_count": len(zero_pairs),
        "dcv_count": len(dcv_pairs),
    }


def generate_demo_dataset(target_dir: str = "demo_data", seed: int = 42, force: bool = False) -> Tuple[str, str, str]:
    meta_path = os.path.join(target_dir, "run_metadata.json")
    zero_path = os.path.join(target_dir, "zero_verification.csv")
    dcv_path = os.path.join(target_dir, "raw_readings.csv")
    _check_overwrite_protection([meta_path, zero_path, dcv_path], force=force, label="demo data")

    os.makedirs(target_dir, exist_ok=True)
    rng = random.Random(seed)

    def quantize(val: float, step: float) -> float:
        return round(val / step) * step

    meta = {
        "run_id": "CAL-2026-1127-34401A-DEMO",
        "calibration_date": "2026-11-27",
        "operator": "Calibration Technician",
        "verifier": "Lead Metrologist",
        "calibration_phase": "As-Found",
        "reference_mode": "SPEC_NOMINAL",
        "is_new_acceptance": False,
        "use_90d_spec": False,
        "force_24h_spec": False,
        "allow_low_n": False,
        "require_math_null_for_dcv": True,
        "allow_partial_plan": False,
        "thermal_emf_halfwidth_uV": 0.2,
        "environment": {"lab_temp_c": 22.5, "std_tcal_c": 21.8, "rel_humidity_pct": 48.0},
        "dut_info": {"manufacturer": "Keysight / Agilent", "model": "34401A", "serial_number": "MY47012345", "terminal": "Front"},
        "dut_config": {
            "warmup_hours": 2.5, "digits": 6.5, "nplc": 100, "autozero": True,
            "input_impedance": {"100mV": ">10GOhm", "1V": ">10GOhm", "10V": ">10GOhm", "100V": "10MOhm", "1000V": "10MOhm"},
        },
        "reference_standard": {
            "manufacturer": "Fluke", "model": "5720A Series II", "serial_number": "7654321",
            "cert_id": "MSL-2026-5720A-001", "cert_cal_date": "2026-06-30", "cert_due_date": "2027-06-30",
            "dc_zeros_days_ago": 12,
            "spec_conformity_confirmed": True,
            "spec_conformity_record_id": "VER-2026-5720A-001",
        },
        "decision_rule": {
            "rule_id": "NON_BINARY_GUARD_BAND",
            "guard_band_factor_r": 1.0,
            "risk_type": "specific",
            "statistical_assumption": (
                "Exact continuous Student-t + Rectangular/Triangular convolution (p=95.45%, GUM G.4.1 Note 1); "
                "conformity evaluated on GUM 7.2.6 matched E_rep and ceiling U_rep"
            ),
            "agreed_with_customer": True,
        },
    }
    with open(meta_path, "w", encoding="utf-8") as f:
        json.dump(meta, f, indent=2, ensure_ascii=False)

    demo_cols = REQUIRED_CSV_COLUMNS + ["terminal"]
    zero_offsets: Dict[str, float] = {}
    with open(zero_path, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=demo_cols)
        w.writeheader()
        for zp in build_5range_zero_plan():
            sp = DUT_34401A_DCV_SPECS[zp.range_id]
            offset = 0.15 * float(Decimal(sp.zero_limit_1y_v))
            zero_offsets[zp.range_id] = quantize(offset, sp.resolution_v)
            sigma = 0.35 * sp.resolution_v if zp.range_id == "100mV" else 0.05 * sp.resolution_v
            for idx in range(1, 11):
                w.writerow({
                    "point_id": zp.point_id, "range_id": zp.range_id, "point_type": "ZERO_SHORT",
                    "nominal_v": 0.0, "ref_actual_v": 0.0, "ref_mode": "COPPER_SHORT",
                    "reading_index": idx, "reading_v": f"{quantize(offset + rng.gauss(0.0, sigma), sp.resolution_v):.10g}",
                    "math_null_applied": "False", "math_null_ref_v": "", "terminal": "Front",
                })

    # Under SPEC_NOMINAL, ref_actual_v equals nominal_v
    with open(dcv_path, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=demo_cols)
        w.writeheader()
        for pt in build_32pt_dcv_plan(include_100mv_zero=False):
            sp = DUT_34401A_DCV_SPECS[pt.range_id]
            ref_actual = pt.nominal_v
            dut_err = pt.nominal_v * 12e-6
            sigma = 0.0 if (pt.range_id == "100V" and abs(pt.nominal_v - 10.0) < 1e-9) else 0.2 * sp.resolution_v
            for idx in range(1, 11):
                val = quantize(ref_actual + dut_err + rng.gauss(0.0, sigma), sp.resolution_v)
                w.writerow({
                    "point_id": pt.point_id, "range_id": pt.range_id, "point_type": "DCV_GAIN",
                    "nominal_v": pt.nominal_v, "ref_actual_v": f"{ref_actual:.10g}", "ref_mode": "SPEC_NOMINAL",
                    "reading_index": idx, "reading_v": f"{val:.10g}",
                    "math_null_applied": "True", "math_null_ref_v": f"{zero_offsets[pt.range_id]:.10g}",
                    "terminal": "Front",
                })

    return meta_path, dcv_path, zero_path


# =============================================================================
# 8. Built-in unit tests (--self-test)
# =============================================================================

class TestDcvCalibrationProcessor(unittest.TestCase):
    def _base_meta(self) -> Dict[str, Any]:
        return {
            "run_id": "T-001", "calibration_date": "2026-11-27", "operator": "Op", "verifier": "Ver",
            "calibration_phase": "As-Found", "reference_mode": "SPEC_NOMINAL",
            "is_new_acceptance": False, "use_90d_spec": False, "force_24h_spec": False,
            "allow_low_n": False, "require_math_null_for_dcv": True, "allow_partial_plan": False,
            "thermal_emf_halfwidth_uV": 0.2,
            "environment": {"lab_temp_c": 22.0, "std_tcal_c": 22.0, "rel_humidity_pct": 50.0},
            "dut_info": {"model": "34401A", "serial_number": "SN1", "terminal": "Front"},
            "dut_config": {
                "warmup_hours": 2.0, "digits": 6.5, "nplc": 100, "autozero": True,
                "input_impedance": {"100mV": ">10GOhm", "1V": ">10GOhm", "10V": ">10GOhm", "100V": "10MOhm", "1000V": "10MOhm"},
            },
            "reference_standard": {
                "model": "5720A", "cert_id": "C1", "cert_cal_date": "2026-06-01",
                "cert_due_date": "2027-06-01", "dc_zeros_days_ago": 10,
                "spec_conformity_confirmed": True, "spec_conformity_record_id": "VER-2026-5720A-001",
            },
            "decision_rule": {
                "rule_id": "NON_BINARY_GUARD_BAND", "guard_band_factor_r": 1.0,
                "risk_type": "specific", "agreed_with_customer": True,
            },
        }

    def test_01_null_uncertainty_and_triangular_convolution(self):
        # 100 V @ +10 V quiet (s=0, s0=0) with Math Null -> Triangular(-d, d)
        pt = RawPointData("P", "100V", "DCV_GAIN", 10.0, 10.0, "SPEC_NOMINAL", [10.0001] * 10, True, 0.0)
        u = evaluate_point_uncertainty(pt, thermal_emf_halfwidth_v=0.2e-6, zero_single_std_v=0.0, zero_n_readings=10)
        self.assertEqual(u.quant_shape, "Triangular")
        self.assertEqual(u.k_branch, "Continuous_t_Tri_Conv")
        self.assertAlmostEqual(u.u_null_res_v * 1e6, 100.0 / math.sqrt(12.0), places=4)
        # u_c = sqrt(19.1327^2 + 2 * 28.8675^2 + 0.1155^2) = 45.086 uV; k ~ 1.948 -> U_rep = 88 uV
        self.assertAlmostEqual(u.u_c_v * 1e6, 45.086, delta=0.01)
        self.assertAlmostEqual(u.k_used, 1.948, delta=0.003)
        self.assertEqual(u.expanded_u_reported_dec_v, Decimal("88e-6"))

        # Non-zero s_0 from zero verification adds Type A noise and finite DOF
        u_s0 = evaluate_point_uncertainty(pt, thermal_emf_halfwidth_v=0.2e-6, zero_single_std_v=30e-6, zero_n_readings=10)
        self.assertAlmostEqual(u_s0.u_null_noise_v * 1e6, 30.0, places=5)
        self.assertGreater(u_s0.u_c_v, u.u_c_v)
        self.assertFalse(math.isinf(u_s0.nu_eff))

    def test_02_continuous_convolution_zero_jump_across_1p5(self):
        # Continuity across ratio = 1.5 for rectangular and triangular convolutions
        k_r1 = exact_t_rect_conv_k9545(1.4999, float("inf"))
        k_r2 = exact_t_rect_conv_k9545(1.5001, float("inf"))
        self.assertLess(abs(k_r1 - k_r2), 0.0005)
        k_t1 = exact_t_tri_conv_k9545(1.4999, float("inf"))
        k_t2 = exact_t_tri_conv_k9545(1.5001, float("inf"))
        self.assertLess(abs(k_t1 - k_t2), 0.0005)
        # Asymptotic limits: Rect -> 1.6532, Tri -> 1.9270, small ratio -> 2.0000
        self.assertAlmostEqual(exact_t_rect_conv_k9545(1000.0, float("inf")), 1.6532, places=3)
        self.assertAlmostEqual(exact_t_tri_conv_k9545(1000.0, float("inf")), 1.9270, places=3)
        self.assertAlmostEqual(exact_t_rect_conv_k9545(0.01, float("inf")), 2.0000, places=3)
        self.assertAlmostEqual(exact_t_tri_conv_k9545(0.01, float("inf")), 2.0000, places=3)

    def test_03_simple_acceptance_fail_not_masked_by_low_tur(self):
        # E = 30 uV > TL = 7 uV with low TUR should still evaluate as Fail
        pt_fail = RawPointData("Z1", "1V", "ZERO_SHORT", 0.0, 0.0, "COPPER_SHORT", [0.0, 60e-6] * 5, False, None)
        c_fail = evaluate_point_conformity(
            evaluate_point_uncertainty(pt_fail), "1_Year", "As-Found", "WITHIN_NO_TC_WINDOW",
            "SIMPLE_ACCEPTANCE", 0.0, "not_evaluable"
        )
        self.assertEqual(c_fail.verdict, "Fail")
        self.assertTrue(c_fail.adjustment_advisory.startswith("Recommend Adjustment"))

        # E = 2 uV <= TL = 7 uV with TUR <= 3 should return Not Evaluable (TUR<=3)
        pt_in_tol = RawPointData("Z2", "1V", "ZERO_SHORT", 0.0, 0.0, "COPPER_SHORT", [-28e-6, 32e-6] * 5, False, None)
        c_ne = evaluate_point_conformity(
            evaluate_point_uncertainty(pt_in_tol), "1_Year", "As-Found", "WITHIN_NO_TC_WINDOW",
            "SIMPLE_ACCEPTANCE", 0.0, "not_evaluable"
        )
        self.assertEqual(c_ne.verdict, "Not Evaluable (TUR<=3)")

    def test_04_nominal_tl_exact_customer_reproducibility(self):
        # TL from nominal_v (10 V -> 400.00 uV); U_rep = 40 uV, E_rep = 360 uV -> AL = 360 uV -> Pass
        pt = RawPointData(
            "P10", "10V", "DCV_GAIN", 10.0, 10.0, "SPEC_NOMINAL",
            [10.0 + 360e-6] * 10, True, 0.0,
        )
        u = evaluate_point_uncertainty(pt)
        c = evaluate_point_conformity(u, "1_Year", "As-Found", "WITHIN_NO_TC_WINDOW", "NON_BINARY_GUARD_BAND", 1.0)
        self.assertEqual(c.tolerance_limit_dec_v, Decimal("0.0004000"))
        self.assertEqual(_fmt_tl_dec(c.tolerance_limit_dec_v, "10V"), "400.00 uV")
        self.assertEqual(u.error_reported_dec_v, Decimal("360e-6"))
        self.assertEqual(u.expanded_u_reported_dec_v, Decimal("40e-6"))
        self.assertEqual(c.acceptance_limit_dec_v, Decimal("360e-6"))
        self.assertEqual(c.verdict, "Pass")

    def test_05_terminal_mandatory_and_front_rear_consistency(self):
        with tempfile.TemporaryDirectory() as tmp:
            # Missing dut_info.terminal fails metadata validation
            m = self._base_meta()
            del m["dut_info"]["terminal"]
            mp_noterm = os.path.join(tmp, "m_noterm.json")
            with open(mp_noterm, "w", encoding="utf-8") as f:
                json.dump(m, f)
            mc = load_and_validate_metadata(mp_noterm)
            self.assertTrue(any("dut_info.terminal" in e for e in mc.errors))

            # Rear zeros combined with Front gains are rejected
            demo_dir = os.path.join(tmp, "demo")
            mp, dp, zp = generate_demo_dataset(demo_dir)
            zp_rear = os.path.join(tmp, "zeros_rear.csv")
            with open(zp, "r", encoding="utf-8") as src, open(zp_rear, "w", encoding="utf-8") as dst:
                dst.write(src.read().replace(",Front", ",Rear"))
            with self.assertRaises(ValidationError) as ctx:
                run_calibration_pipeline(mp, dp, os.path.join(tmp, "out_mismatch"), zp_rear)
            self.assertIn("Terminal mismatch", str(ctx.exception))

    def test_06_spec_nominal_forbids_forged_actual_value(self):
        with tempfile.TemporaryDirectory() as tmp:
            bad_nom = os.path.join(tmp, "bad_nom.csv")
            with open(bad_nom, "w", encoding="utf-8") as f:
                f.write(",".join(REQUIRED_CSV_COLUMNS) + "\n")
                f.write("P1,10V,DCV_GAIN,10.0,10.000002,SPEC_NOMINAL,1,10.0001,True,0.0\n")
            with self.assertRaises(ValidationError) as ctx:
                load_and_validate_readings_csv(bad_nom, min_readings=1)
            self.assertIn("must equal nominal_v", str(ctx.exception))

            # Blank ref_actual_v defaults to nominal_v under SPEC_NOMINAL
            ok_nom = os.path.join(tmp, "ok_nom.csv")
            with open(ok_nom, "w", encoding="utf-8") as f:
                f.write(",".join(REQUIRED_CSV_COLUMNS) + "\n")
                for i in range(1, 11):
                    f.write(f"P1,10V,DCV_GAIN,10.0,,SPEC_NOMINAL,{i},10.0001,True,0.0\n")
            pts = load_and_validate_readings_csv(ok_nom, min_readings=10)
            self.assertEqual(pts[0].ref_actual_v, 10.0)

    def test_07_cert_mode_disabled_and_17025_644_gate(self):
        # CERT_PLUS_DRIFT disabled in uncertainty engine
        with self.assertRaises(ValueError) as ctx_u:
            calc_5720a_std_uncertainty_v(10.0, mode="CERT_PLUS_DRIFT", cert_u_v=10e-6, cert_k=2.0, drift_halfwidth_v=1e-6)
        self.assertIn("not yet validated", str(ctx_u.exception))

        with tempfile.TemporaryDirectory() as tmp:
            # CERT_ACTUAL disabled in metadata
            m_cert = self._base_meta()
            m_cert["reference_mode"] = "CERT_ACTUAL"
            p_cert = os.path.join(tmp, "m_cert.json")
            with open(p_cert, "w", encoding="utf-8") as f:
                json.dump(m_cert, f)
            mc = load_and_validate_metadata(p_cert)
            self.assertTrue(any("not yet validated" in e for e in mc.errors))

            # CERT_PLUS_DRIFT disabled in CSV loader
            csv_cert = os.path.join(tmp, "cert.csv")
            with open(csv_cert, "w", encoding="utf-8") as f:
                f.write(",".join(REQUIRED_CSV_COLUMNS) + "\n")
                f.write("P1,10V,DCV_GAIN,10.0,10.0,CERT_PLUS_DRIFT,1,10.0,True,0.0\n")
            with self.assertRaises(ValidationError) as ctx_csv:
                load_and_validate_readings_csv(csv_cert, min_readings=1)
            self.assertIn("not yet validated", str(ctx_csv.exception))

            # Pre-use conformity gate rejects unconfirmed standard or blank record ID
            m_no644 = self._base_meta()
            m_no644["reference_standard"]["spec_conformity_confirmed"] = False
            m_no644["reference_standard"]["spec_conformity_record_id"] = "   "
            p_644 = os.path.join(tmp, "m_644.json")
            with open(p_644, "w", encoding="utf-8") as f:
                json.dump(m_no644, f)
            mc_644 = load_and_validate_metadata(p_644)
            self.assertTrue(any("spec_conformity_confirmed" in e for e in mc_644.errors))
            self.assertTrue(any("spec_conformity_record_id" in e for e in mc_644.errors))

    def test_08_zero_adjacent_code_typeb_bound_vs_true_noise(self):
        # 1000 V @ +100 V (d = 1 mV): adjacent-code zero jump sets u_null_noise = d/sqrt(6) (Type B),
        # giving u_null = d/2 = 0.5 mV and U_rep = 1.3 mV.
        pt = RawPointData("P100", "1000V", "DCV_GAIN", 100.0, 100.0, "SPEC_NOMINAL", [100.001] * 9 + [100.002], True, 0.002)
        u_adj = evaluate_point_uncertainty(pt, zero_single_std_v=0.5164e-3, zero_n_readings=10, zero_span_v=1.0e-3)
        self.assertAlmostEqual(u_adj.u_null_noise_v, 1.0e-3 / math.sqrt(6.0), places=9)
        self.assertAlmostEqual(u_adj.u_null_v, 0.5e-3, places=9)
        self.assertEqual(u_adj.expanded_u_reported_dec_v, Decimal("0.0013"))
        self.assertGreater(u_adj.nu_eff, 1000.0)
        self.assertTrue(any("INFO_NULL_ADJACENT_CODE" in f for f in u_adj.flags))

        # Quiet gain reading (s = 0) with adjacent-code zero jump keeps nu_eff infinite and U_rep = 1.3 mV
        pt_quiet = RawPointData("P100Q", "1000V", "DCV_GAIN", 100.0, 100.0, "SPEC_NOMINAL", [100.001] * 10, True, 0.002)
        u_adj_q = evaluate_point_uncertainty(pt_quiet, zero_single_std_v=0.5164e-3, zero_n_readings=10, zero_span_v=1.0e-3)
        self.assertTrue(math.isinf(u_adj_q.nu_eff))
        self.assertEqual(u_adj_q.expanded_u_reported_dec_v, Decimal("0.0013"))

        # Multi-code zero spread (span = 2d > d) retains s_0 as Type A
        u_real = evaluate_point_uncertainty(pt, zero_single_std_v=0.6e-3, zero_n_readings=10, zero_span_v=2.0e-3)
        self.assertAlmostEqual(u_real.u_null_noise_v, 0.6e-3, places=9)
        self.assertLess(u_real.nu_eff, 100.0)
        self.assertGreater(float(u_real.expanded_u_reported_dec_v), 0.0015)
        self.assertFalse(any("INFO_NULL_ADJACENT_CODE" in f for f in u_real.flags))

    def test_09_gain_floor_correlated_type_a_dof(self):
        # Still zero (span=0, s_0=0) with noisy gain readings (1000 V @ +100 V, d=1 mV)
        gain_vals = [100.000, 100.001, 100.001, 100.001, 100.001, 100.001, 100.001, 100.002, 100.002, 100.001]
        pt = RawPointData("P100N", "1000V", "DCV_GAIN", 100.0, 100.0, "SPEC_NOMINAL", gain_vals, True, 0.0)
        u = evaluate_point_uncertainty(pt, zero_single_std_v=0.0, zero_n_readings=10, zero_span_v=0.0)
        self.assertGreater(u.std_dev_v, 0.4e-3)
        self.assertAlmostEqual(u.u_null_noise_v, u.std_dev_v, places=12)
        self.assertTrue(any("INFO_NULL_NOISE_GAIN_FLOOR" in f for f in u.flags))
        expected_nu = u.u_c_v ** 4 / ((u.u_a_v ** 2 + u.u_null_noise_v ** 2) ** 2 / (len(gain_vals) - 1))
        self.assertAlmostEqual(u.nu_eff, expected_nu, places=6)
        self.assertLess(u.nu_eff, 100.0)
        self.assertTrue(any("TypeA_nu=9" in f for f in u.flags))
        self.assertGreaterEqual(float(u.expanded_u_reported_dec_v), 0.0014)

        # Adjacent-code zero overridden by larger gain noise
        noisy_vals = [100.000, 100.000, 100.001, 100.001, 100.001, 100.001, 100.002, 100.002, 100.002, 100.001]
        pt2 = RawPointData("P100H", "1000V", "DCV_GAIN", 100.0, 100.0, "SPEC_NOMINAL", noisy_vals, True, 0.001)
        u2 = evaluate_point_uncertainty(pt2, zero_single_std_v=0.5164e-3, zero_n_readings=10, zero_span_v=1.0e-3)
        self.assertAlmostEqual(u2.u_null_noise_v, u2.std_dev_v, places=12)
        expected_nu2 = u2.u_c_v ** 4 / ((u2.u_a_v ** 2 + u2.u_null_noise_v ** 2) ** 2 / (len(noisy_vals) - 1))
        self.assertAlmostEqual(u2.nu_eff, expected_nu2, places=6)
        self.assertTrue(any("TypeA_nu=9" in f for f in u2.flags))

        # Multi-code zero (span = 2d > d) overridden by larger gain s stays finite Type A
        u3 = evaluate_point_uncertainty(pt2, zero_single_std_v=0.6e-3, zero_n_readings=10, zero_span_v=2.0e-3)
        self.assertAlmostEqual(u3.u_null_noise_v, u3.std_dev_v, places=12)
        self.assertAlmostEqual(u3.nu_eff, expected_nu2, places=6)
        self.assertLess(u3.nu_eff, 100.0)


# =============================================================================
# 9. CLI entrypoint
# =============================================================================

def main() -> None:
    parser = argparse.ArgumentParser(description="Keysight 34401A DCV Calibration Data Processor (Fluke 5720A)")
    parser.add_argument("--demo", action="store_true", help="Generate demo_data/ and execute full demo pipeline")
    parser.add_argument("--self-test", action="store_true", help="Run built-in metrology unit & hand-calc verification")
    parser.add_argument("--meta", help="Path to run_metadata.json")
    parser.add_argument("--readings", help="Path to raw_readings.csv")
    parser.add_argument("--zeros", default=None, help="Optional path to zero_verification.csv (5-range Math Null OFF)")
    parser.add_argument("--out", default="output_reports", help="Output directory for CSV/JSON/TXT reports")
    parser.add_argument("--force", action="store_true", help="Allow overwriting existing demo_data or report files")
    args = parser.parse_args()

    if args.self_test:
        suite = unittest.defaultTestLoader.loadTestsFromTestCase(TestDcvCalibrationProcessor)
        res = unittest.TextTestRunner(verbosity=2).run(suite)
        sys.exit(0 if res.wasSuccessful() else 1)

    try:
        if args.demo:
            meta_p, dcv_p, zero_p = generate_demo_dataset("demo_data", force=args.force)
            result = run_calibration_pipeline(meta_p, dcv_p, args.out, zero_p, force=args.force)
        else:
            if not args.meta or not args.readings:
                parser.error("Production mode requires --meta and --readings (or use --demo / --self-test).")
            result = run_calibration_pipeline(args.meta, args.readings, args.out, args.zeros, force=args.force)
    except ValidationError as exc:
        print(f"[ERROR] Metrology Validation Failed:\n{exc}", file=sys.stderr)
        sys.exit(10)
    except FileNotFoundError as exc:
        print(f"[ERROR] Input file not found: {exc.filename or exc}", file=sys.stderr)
        sys.exit(3)
    except json.JSONDecodeError as exc:
        print(f"[ERROR] Invalid JSON syntax in metadata file (line {exc.lineno}, col {exc.colno}): {exc.msg}", file=sys.stderr)
        sys.exit(4)
    except PermissionError as exc:
        print(f"[ERROR] File or directory permission denied: {exc.filename or exc}", file=sys.stderr)
        sys.exit(5)
    except (ValueError, OSError) as exc:
        print(f"[ERROR] Execution error: {exc}", file=sys.stderr)
        sys.exit(6)

    with open(result["output_files"]["txt"], "r", encoding="utf-8") as f:
        print(f.read())
    print("Exported reports:", result["output_files"])


if __name__ == "__main__":
    main()
