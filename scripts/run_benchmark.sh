#!/usr/bin/env bash
# Benchmark runner: FEA transient vs PyMKF for all 24 MAS examples
# Outputs a TSV file with extracted numbers

EXAMPLES_DIR="/home/alf/OpenMagnetics/MAS/examples"
SCRIPTS_DIR="/home/alf/OpenMagnetics/FEM/scripts"
SCRATCH="/home/alf/OpenMagnetics/FEM/scratch/elmer"
RESULTS_FILE="/home/alf/OpenMagnetics/FEM/benchmark_results.tsv"
TIMEOUT=600  # 10 minutes

echo -e "idx\tname\tL_FEM\tP_cu_FEM\tP_core_FEM\tB_peak_FEM\tL_PyMKF\tP_cu_PyMKF\tP_core_PyMKF\tB_peak_PyMKF\tnotes_FEM\tnotes_PyMKF" > "$RESULTS_FILE"

idx=0
for example in "$EXAMPLES_DIR"/*.json; do
    idx=$((idx+1))
    name=$(basename "$example" .json)
    echo ""
    echo "=== [$idx] $name ==="

    # Clean scratch
    rm -rf "$SCRATCH"

    # Run FEA
    echo "  Running FEA transient..."
    FEA_OUT=$(timeout $TIMEOUT python3 "$SCRIPTS_DIR/solve_full.py" --transient --periods 2 --steps 100 "$example" 2>&1)
    FEA_STATUS=$?

    if [ $FEA_STATUS -eq 124 ]; then
        L_FEM=""; P_cu_FEM=""; P_core_FEM=""; B_peak_FEM=""
        NOTES_FEM="timeout"
    elif [ $FEA_STATUS -ne 0 ]; then
        L_FEM=""; P_cu_FEM=""; P_core_FEM=""; B_peak_FEM=""
        # Extract last error line
        NOTES_FEM=$(echo "$FEA_OUT" | grep -i "error\|traceback\|exception" | tail -1 | cut -c1-80)
        [ -z "$NOTES_FEM" ] && NOTES_FEM="crash(${FEA_STATUS})"
    else
        L_FEM=$(echo "$FEA_OUT" | grep "L_m (flux-linkage)" | grep -oP '[\d.]+(?= nH)')
        P_cu_FEM=$(echo "$FEA_OUT" | grep "P_cu (winding)" | grep -oP '[\d.]+(?= µW)')
        P_core_FEM=$(echo "$FEA_OUT" | grep "P_core (iGSE)" | grep -oP '[\d.]+(?= µW)')
        B_peak_FEM=$(echo "$FEA_OUT" | grep "B_peak (core max)" | grep -oP '[\d.]+(?= mT)')
        NOTES_FEM="ok"
    fi

    echo "  FEA: L=$L_FEM nH  P_cu=$P_cu_FEM µW  P_core=$P_core_FEM µW  B_peak=$B_peak_FEM mT  [$NOTES_FEM]"

    # Run PyMKF comparison
    echo "  Running PyMKF comparison..."
    PY_OUT=$(timeout 120 python3.11 "$SCRIPTS_DIR/compare_pyom.py" "$example" 2>&1)
    PY_STATUS=$?

    if [ $PY_STATUS -eq 124 ]; then
        L_PyMKF=""; P_cu_PyMKF=""; P_core_PyMKF=""; B_peak_PyMKF=""
        NOTES_PyMKF="timeout"
    elif [ $PY_STATUS -ne 0 ]; then
        L_PyMKF=""; P_cu_PyMKF=""; P_core_PyMKF=""; B_peak_PyMKF=""
        NOTES_PyMKF=$(echo "$PY_OUT" | grep -i "error\|traceback\|exception" | tail -1 | cut -c1-80)
        [ -z "$NOTES_PyMKF" ] && NOTES_PyMKF="crash(${PY_STATUS})"
    else
        L_PyMKF=$(echo "$PY_OUT" | grep "L (PyMKF)" | grep -oP '[\d.]+(?= nH)')
        P_core_PyMKF=$(echo "$PY_OUT" | grep "P_core (PyMKF)" | grep -oP '[\d.]+(?= µW)')
        B_peak_PyMKF=$(echo "$PY_OUT" | grep "B_peak (PyMKF)" | grep -oP '[\d.]+(?= mT)')
        # windingLosses is in Watts, convert to µW
        WL_W=$(echo "$PY_OUT" | grep "windingLosses" | grep -oP '[\d.e+\-]+' | head -1)
        if [ -n "$WL_W" ]; then
            P_cu_PyMKF=$(python3 -c "print(f'{float(\"$WL_W\")*1e6:.3f}')" 2>/dev/null)
        else
            P_cu_PyMKF=""
        fi
        NOTES_PyMKF="ok"
    fi

    echo "  PyMKF: L=$L_PyMKF nH  P_cu=$P_cu_PyMKF µW  P_core=$P_core_PyMKF µW  B_peak=$B_peak_PyMKF mT  [$NOTES_PyMKF]"

    echo -e "$idx\t$name\t$L_FEM\t$P_cu_FEM\t$P_core_FEM\t$B_peak_FEM\t$L_PyMKF\t$P_cu_PyMKF\t$P_core_PyMKF\t$B_peak_PyMKF\t$NOTES_FEM\t$NOTES_PyMKF" >> "$RESULTS_FILE"

done

echo ""
echo "=== DONE. Results in $RESULTS_FILE ==="
