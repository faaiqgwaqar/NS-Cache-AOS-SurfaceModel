#!/usr/bin/env python3
"""Compare a tiny gcDRAM macro with and without the AOS access-transistor model."""

import pathlib
import re
import subprocess
import tempfile


SRC_DIR = pathlib.Path(__file__).resolve().parents[1]
ROOT_DIR = SRC_DIR.parent


BASE_CELL = """-MemCellType: gcDRAM

-CellArea (F^2): 60
-CellAspectRatio: 1.46

-ReadMode: voltage

-AccessType: CMOS
-AccessCMOSWidth (F): 1.31

-DRAMCellCapacitance (F): 13e-15
-ResetVoltage (V): vdd
-SetVoltage (V): vdd

-MinSenseVoltage (mV): 10
-RetentionTime (us): 100
-Temperature (K): 300
"""


AOS_CELL_APPEND = """
-OxideTransistor: true

-OxideReadTransistorTemperature (K): 300
-OxideReadTransistorWidth (m): 200e-9
-OxideReadTransistorLength (m): 50e-9
-OxideReadTransistorOverlapCapacitance (F): 30e-18
-OxideReadTransistorMobility (cm^2/Vs): 20

-OxideWriteTransistorTemperature (K): 300
-OxideWriteTransistorWidth (m): 100e-9
-OxideWriteTransistorLength (m): 50e-9
-OxideWriteTransistorOverlapCapacitance (F): 35e-18
-OxideWriteTransistorMobility (cm^2/Vs): 25
-OxideWriteTransistorHoldVoltage (V): 0
-OxideWriteTransistorBoostVoltage (V): vdd
"""


CONFIG_TEMPLATE = """-DesignTarget: cache
-CacheAccessMode: Normal
-Associativity (for cache only): 1

-ProcessNode: 14

-Capacity (KB): 1
-WordWidth (bit): 64

-DeviceRoadmap: LOP

-LocalWireType: LocalAggressive
-LocalWireRepeaterType: RepeatedNone
-LocalWireUseLowSwing: No

-GlobalWireType: GlobalAggressive
-GlobalWireRepeaterType: RepeatedNone
-GlobalWireUseLowSwing: No

-Routing: H-tree

-InternalSensing: true

-MemoryCellInputFile: {cell_file}

-Temperature (K): 300

-OptimizationTarget: WriteLatency
-EnablePruning: No
-NSWiring: true

-ForceBank (Total AxB, Active CxD): 1x1, 1x1
-ForceSubArray (Total AxB, Active CxD): 1x1, 1x1
-ForceMuxSenseAmp: 1
-ForceMuxOutputLev1: 1
-ForceMuxOutputLev2: 1

-BufferDesignOptimization: latency

-StackedDieCount: 1
-PartitionGranularity: 0
-LocalTSVProjection: 0
-GlobalTSVProjection: 0
-TSVRedundancy: 1.0
"""


UNIT_SCALE = {
    "ps": 1e-12,
    "ns": 1e-9,
    "us": 1e-6,
    "ms": 1e-3,
    "s": 1.0,
    "mm^2": 1.0,
    "pJ": 1e-12,
    "nJ": 1e-9,
    "uJ": 1e-6,
    "mJ": 1e-3,
    "J": 1.0,
    "pW": 1e-12,
    "nW": 1e-9,
    "uW": 1e-6,
    "mW": 1e-3,
    "W": 1.0,
    "B/s": 1.0,
    "KB/s": 1e3,
    "MB/s": 1e6,
    "GB/s": 1e9,
    "TB/s": 1e12,
}


def build_binary(tmpdir):
    binary = pathlib.Path(tmpdir) / "nsc_gcdram_compare"
    sources = sorted(str(path) for path in SRC_DIR.glob("*.cpp"))
    subprocess.check_call(["g++", "-Wall", *sources, "-o", str(binary)])
    return binary


def write_case_files(tmpdir, name, cell_text):
    tmpdir = pathlib.Path(tmpdir)
    cell = tmpdir / f"{name}.cell"
    cfg = tmpdir / f"{name}.cfg"
    cell.write_text(cell_text, encoding="utf-8")
    cfg.write_text(CONFIG_TEMPLATE.format(cell_file=cell), encoding="utf-8")
    return cfg


def parse_scaled(output, label, units):
    pattern = rf"{re.escape(label)}\s*=\s*([0-9.+eE-]+)({'|'.join(re.escape(unit) for unit in units)})"
    match = re.search(pattern, output)
    if not match:
        raise AssertionError(f"Could not find '{label}' in simulator output")
    return float(match.group(1)) * UNIT_SCALE[match.group(2)]


def parse_area_breakdown(output, label):
    pattern = rf"{re.escape(label)}\s*=.*=\s*([0-9.+eE-]+)mm\^2"
    match = re.search(pattern, output)
    if not match:
        raise AssertionError(f"Could not find '{label}' in simulator output")
    return float(match.group(1))


def parse_metrics(output):
    solutions = re.search(r"numSolutions\s*=\s*(\d+)\s*/\s*numDesigns\s*=\s*(\d+)", output)
    if not solutions:
        raise AssertionError("Could not find numSolutions/numDesigns in simulator output")

    return {
        "solutions": int(solutions.group(1)),
        "designs": int(solutions.group(2)),
        "total_area": parse_scaled(output, "Total Area", ("mm^2",)),
        "data_array_area": parse_area_breakdown(output, "Data Array Area"),
        "tag_array_area": parse_area_breakdown(output, "Tag Array Area"),
        "cache_hit_latency": parse_scaled(output, "Cache Hit Latency", ("ps", "ns", "us", "ms", "s")),
        "cache_miss_latency": parse_scaled(output, "Cache Miss Latency", ("ps", "ns", "us", "ms", "s")),
        "cache_write_latency": parse_scaled(output, "Cache Write Latency", ("ps", "ns", "us", "ms", "s")),
        "cache_refresh_latency": parse_scaled(output, "Cache Refresh Latency", ("ps", "ns", "us", "ms", "s")),
        "data_read_bandwidth": parse_scaled(output, "Read Bandwidth", ("B/s", "KB/s", "MB/s", "GB/s", "TB/s")),
        "data_write_bandwidth": parse_scaled(output, "Write Bandwidth", ("B/s", "KB/s", "MB/s", "GB/s", "TB/s")),
        "cache_hit_energy": parse_scaled(output, "Cache Hit Dynamic Energy", ("pJ", "nJ", "uJ", "mJ", "J")),
        "cache_miss_energy": parse_scaled(output, "Cache Miss Dynamic Energy", ("pJ", "nJ", "uJ", "mJ", "J")),
        "cache_write_energy": parse_scaled(output, "Cache Write Dynamic Energy", ("pJ", "nJ", "uJ", "mJ", "J")),
        "cache_refresh_energy": parse_scaled(output, "Cache Refresh Dynamic Energy", ("pJ", "nJ", "uJ", "mJ", "J")),
        "cache_leakage_power": parse_scaled(output, "Cache Total Leakage Power", ("pW", "nW", "uW", "mW", "W")),
        "cache_refresh_power": parse_scaled(output, "Cache Refresh Power", ("pW", "nW", "uW", "mW", "W")),
    }


def run_case(binary, cfg):
    proc = subprocess.run(
        [str(binary), str(cfg)],
        cwd=ROOT_DIR,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        timeout=60,
    )
    if proc.returncode != 0:
        raise AssertionError(proc.stdout)
    return proc.stdout, parse_metrics(proc.stdout)


def format_seconds(seconds):
    return f"{seconds * 1e9:.3f} ns"


def format_area(area_mm2):
    return f"{area_mm2:.6f} mm^2"


def format_energy(joules):
    if joules >= 1e-6:
        return f"{joules * 1e6:.3f} uJ"
    if joules >= 1e-9:
        return f"{joules * 1e9:.3f} nJ"
    return f"{joules * 1e12:.3f} pJ"


def format_power(watts):
    if watts >= 1e-3:
        return f"{watts * 1e3:.3f} mW"
    if watts >= 1e-6:
        return f"{watts * 1e6:.3f} uW"
    if watts >= 1e-9:
        return f"{watts * 1e9:.3f} nW"
    return f"{watts * 1e12:.3f} pW"


def format_bandwidth(bytes_per_second):
    if bytes_per_second >= 1e12:
        return f"{bytes_per_second / 1e12:.3f} TB/s"
    if bytes_per_second >= 1e9:
        return f"{bytes_per_second / 1e9:.3f} GB/s"
    if bytes_per_second >= 1e6:
        return f"{bytes_per_second / 1e6:.3f} MB/s"
    if bytes_per_second >= 1e3:
        return f"{bytes_per_second / 1e3:.3f} KB/s"
    return f"{bytes_per_second:.3f} B/s"


def format_delta(baseline, aos):
    if baseline == 0:
        return "n/a"
    return f"{((aos - baseline) / baseline) * 100:+.2f}%"


def print_comparison_table(baseline, aos):
    rows = [
        ("Total area", "total_area", format_area),
        ("Data array area", "data_array_area", format_area),
        ("Tag array area", "tag_array_area", format_area),
        ("Cache hit latency", "cache_hit_latency", format_seconds),
        ("Cache miss latency", "cache_miss_latency", format_seconds),
        ("Cache write latency", "cache_write_latency", format_seconds),
        ("Cache refresh latency", "cache_refresh_latency", format_seconds),
        ("Data read bandwidth", "data_read_bandwidth", format_bandwidth),
        ("Data write bandwidth", "data_write_bandwidth", format_bandwidth),
        ("Cache hit energy", "cache_hit_energy", format_energy),
        ("Cache miss energy", "cache_miss_energy", format_energy),
        ("Cache write energy", "cache_write_energy", format_energy),
        ("Cache refresh energy", "cache_refresh_energy", format_energy),
        ("Cache leakage power", "cache_leakage_power", format_power),
        ("Cache refresh power", "cache_refresh_power", format_power),
    ]

    print("gcDRAM tiny macro AOS comparison passed.")
    print(f"  designs checked: baseline {baseline['solutions']} / {baseline['designs']}, "
          f"AOS {aos['solutions']} / {aos['designs']}")
    print("")
    print(f"{'Metric':<24} {'Baseline':>16} {'AOS':>16} {'Delta':>10}")
    print("-" * 70)
    for label, key, formatter in rows:
        print(f"{label:<24} {formatter(baseline[key]):>16} {formatter(aos[key]):>16} "
              f"{format_delta(baseline[key], aos[key]):>10}")


def main():
    with tempfile.TemporaryDirectory() as tmpdir:
        binary = build_binary(tmpdir)
        baseline_cfg = write_case_files(tmpdir, "gcdram_cmos", BASE_CELL)
        aos_cfg = write_case_files(tmpdir, "gcdram_aos", BASE_CELL + AOS_CELL_APPEND)

        baseline_output, baseline = run_case(binary, baseline_cfg)
        aos_output, aos = run_case(binary, aos_cfg)

    if baseline["solutions"] != 1 or baseline["designs"] != 1:
        raise AssertionError(f"Unexpected baseline design count: {baseline['solutions']} / {baseline['designs']}")
    if aos["solutions"] != 1 or aos["designs"] != 1:
        raise AssertionError(f"Unexpected AOS design count: {aos['solutions']} / {aos['designs']}")
    if "Write Oxide Transistor" not in aos_output:
        raise AssertionError("AOS run did not print write oxide transistor parameters")
    if "Write Oxide Transistor" in baseline_output:
        raise AssertionError("Baseline run unexpectedly printed oxide transistor parameters")
    if baseline["cache_write_latency"] == aos["cache_write_latency"]:
        raise AssertionError("AOS and baseline write latency are identical; comparison did not exercise the AOS path")
    if baseline["data_write_bandwidth"] == aos["data_write_bandwidth"]:
        raise AssertionError("AOS and baseline write bandwidth are identical; comparison did not exercise the AOS path")

    print_comparison_table(baseline, aos)


if __name__ == "__main__":
    main()
