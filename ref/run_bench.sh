#!/usr/bin/env bash
set -euo pipefail

CORE=2
REPEAT=30
LEVELS=("1" "3" "5")

BIN_KEYGEN=./bench_keygen
BIN_SIGN=./bench_sign
BIN_VERIFY=./bench_verify

TURBO_FILE="/sys/devices/system/cpu/intel_pstate/no_turbo"

sudo sysctl -w kernel.perf_event_paranoid=1

# ---------- save CPU state ----------
echo "[*] Saving CPU state"

OLD_GOV=$(cat /sys/devices/system/cpu/cpu0/cpufreq/scaling_governor 2>/dev/null || echo "")
if [ -f "$TURBO_FILE" ]; then
    OLD_TURBO=$(cat "$TURBO_FILE")
else
    OLD_TURBO=""
fi

restore_state() {
    echo
    echo "[*] Restoring CPU state"

    if [ -n "${OLD_GOV}" ]; then
        sudo cpupower frequency-set -g "$OLD_GOV" >/dev/null 2>&1 || true
        echo "  governor -> $OLD_GOV"
    fi

    if [ -n "${OLD_TURBO}" ]; then
        echo "$OLD_TURBO" | sudo tee "$TURBO_FILE" >/dev/null
        echo "  turbo -> $OLD_TURBO"
    fi
}

trap restore_state EXIT

# ---------- set stable benchmarking mode ----------
echo "[*] Setting CPU governor to performance"
sudo cpupower frequency-set -g performance >/dev/null 2>&1 || true

if [ -f "$TURBO_FILE" ]; then
    echo "[*] Disabling turbo boost"
    echo 1 | sudo tee "$TURBO_FILE" >/dev/null
fi

echo "[*] Using core $CORE"
echo "[*] perf repetitions: $REPEAT"
echo

# ---------- helpers ----------
extract_cycles() {
    grep 'cycles:u' | awk '{print $1}' | tr -d ','
}

extract_instr() {
    grep 'instructions:u' | awk '{print $1}' | tr -d ','
}

extract_reps() {
    grep -oP '\(\K[0-9]+(?= reps\))' | head -1
}

run_perf_one() {
    local bin="$1"
    local name="$2"

    local out
    out=$(taskset -c "$CORE" perf stat -r "$REPEAT" -e cycles:u,instructions:u "$bin" 2>&1)

    local cycles instr reps elapsed
    cycles=$(printf "%s\n" "$out" | grep 'cycles:u' | awk '{print $1}' | tr -d ',')
    instr=$(printf "%s\n" "$out" | grep 'instructions:u' | awk '{print $1}' | tr -d ',')
    reps=$(printf "%s\n" "$out" | grep -oP '\(\K[0-9]+(?= reps\))' | head -1)
    elapsed=$(printf "%s\n" "$out" | grep 'seconds time elapsed' | awk '{print $1}')

    if [ -z "${reps}" ]; then
        echo "[!] Could not detect REPS in $name output; assuming 1"
        reps=1
    fi

    local cyc_per_op time_per_op_ms ipc
    cyc_per_op=$(echo "$cycles / $reps" | bc -l)
    time_per_op_ms=$(echo "1000 * $elapsed / $reps" | bc -l)
    ipc=$(echo "$instr / $cycles" | bc -l)

    printf "%s cycles/op: %.0f\n" "$name" "$cyc_per_op" >&2
    printf "%s time/op:   %.3f ms\n" "$name" "$time_per_op_ms" >&2
    printf "%s IPC:       %.3f\n" "$name" "$ipc" >&2
    echo >&2

    printf "%.0f %.6f %.3f\n" "$cyc_per_op" "$ipc" "$time_per_op_ms"
}

# ---------- results header ----------
echo "level,op,cycles_per_op,ipc,time_per_op_ms" > bench_results.csv

# ---------- main loop ----------
for lvl in "${LEVELS[@]}"; do
    echo "============================================================"
    echo "[*] Building LEVEL=$lvl"
    echo "============================================================"

    make clean
    make LEVEL="$lvl" BIN=bench_keygen
    make LEVEL="$lvl" BIN=bench_sign
    make LEVEL="$lvl" BIN=bench_verify

    if [ ! -x "$BIN_KEYGEN" ] || [ ! -x "$BIN_SIGN" ] || [ ! -x "$BIN_VERIFY" ]; then
        echo "[!] Expected binaries not found after build:"
        echo "    $BIN_KEYGEN"
        echo "    $BIN_SIGN"
        echo "    $BIN_VERIFY"
        exit 1
    fi

    echo
    echo "[*] Running benchmarks for LEVEL=$lvl"
    echo

    read -r kg_cycles kg_ipc kg_ms < <(run_perf_one "$BIN_KEYGEN" "keygen")
    read -r sg_cycles sg_ipc sg_ms < <(run_perf_one "$BIN_SIGN"   "sign")
    read -r vf_cycles vf_ipc vf_ms < <(run_perf_one "$BIN_VERIFY" "verify")

    echo "$lvl,keygen,$kg_cycles,$kg_ipc,$kg_ms" >> bench_results.csv
    echo "$lvl,sign,$sg_cycles,$sg_ipc,$sg_ms"   >> bench_results.csv
    echo "$lvl,verify,$vf_cycles,$vf_ipc,$vf_ms" >> bench_results.csv
done

echo
echo "[*] Done"
echo
echo "[*] CSV written to bench_results.csv"
echo
cat bench_results.csv

