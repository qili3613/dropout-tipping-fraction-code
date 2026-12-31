set -e
mkdir -p results figure
Rscript scripts/udca_tables.R
Rscript scripts/earlier_closure.R
Rscript scripts/missing_patients.R
Rscript scripts/entry_period.R
Rscript scripts/hazard_ratios.R
Rscript scripts/chosen_by_prognosis.R
Rscript scripts/random_selection.R
Rscript scripts/figure_data.R
Rscript scripts/dornase_tables.R
Rscript scripts/harder_cases_added.R
Rscript scripts/exact_example.R
Rscript scripts/near_one.R
Rscript scripts/best_price_error.R
Rscript tests/random_laws.R
Rscript tests/check.R
Rscript tests/missing_patients.R
python3 tests/linear_program.py
if command -v wolframscript > /dev/null; then
  wolframscript -file scripts/figure.wl
  pdftoppm -r 600 -png -singlefile figure/figure1.pdf figure/figure1
fi
mkdir -p results/parts
s=11; for d in spread heavy early crossing kink; do Rscript scripts/main_simulation.R 4000 $s results/parts/sim_$d.csv $d; s=$((s+1)); done
s=71; for d in spread heavy early crossing; do Rscript scripts/exact_times.R 4000 $s $d results/parts/fine_$d.csv; s=$((s+1)); done
awk 'FNR > 1 || NR == 1' results/parts/sim_spread.csv results/parts/sim_heavy.csv results/parts/sim_early.csv results/parts/sim_crossing.csv results/parts/sim_kink.csv > results/simulation.csv
awk 'FNR > 1 || NR == 1' results/parts/fine_spread.csv results/parts/fine_heavy.csv results/parts/fine_early.csv results/parts/fine_crossing.csv > results/fine.csv
Rscript scripts/average_timing.R
Rscript scripts/small_trials.R
Rscript scripts/harder_cases.R
Rscript scripts/rare_early_events.R
Rscript scripts/like_first_example.R
Rscript scripts/rare_after_loss.R
Rscript scripts/rare_early_withdrawals.R
python3 scripts/tables.py
