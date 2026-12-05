# Independent calibration and fixed-holdout comparisons (F37–F61)

This release contains English experiment records, grouped numerical results and the available replay scripts. **These are ordinary pedestrian recordings, not sensor measurements on mandatory street transfers.** The [main findings ledger](../FINDINGS.md) traces the scientific decisions. All added blocks affect calibration only; the fitting source, models, masks, original S1 calibration and test roles were preserved.

- [F37–F38: add P04, then audit P02 timing](F37_F38.md)
- [F39–F42: localize coverage loss and test the observed endpoint frame](F39_F42.md)
- [F43: independently check endpoint evidence on the difficult walk](F43.md)
- [F44: apply the same reference check to the other walk](F44.md)
- [F45: derive a third-block calibration threshold before scoring it](F45.md)
- [F46: screen P01 before model scoring](F46.md)
- [F47: freeze the three-block pads](F47.md)
- [F48: replay all three calibrations on unchanged holdouts](F48.md)
- [F49: test the two eligible frozen pads on a newly held-out walk](F49.md)
- [F50: audit the missing cross-app anchor before scoring P02](F50.md)

- [F51: test three frozen pads on a previously unused Tampere handheld pass](F51.md)
- [F52: compare three pads on the remaining Tampere campus walks](F52.md)
- [F53: decompose missed-interval penalties on the two OnePlus walks](F53.md)
- [F54: check how far coverage alone explains the interval-score direction](F54.md)
- [F55: check whether calibration changes the signed mask comparison](F55.md)
- [F56: reveal two independent flank positions on fixed campus holdouts](F56.md)
- [F57: check the same reference reveal on the fixed P03 holdout](F57.md)
- [F58: assess the fixed equal-budget native sparse draw on P03](F58.md)
- [F59: check five fixed equal-budget sparse draws on the same P03 windows](F59.md)
- [F60: repeat the S5 sparse comparator on the fixed ULISS S2 holdout](F60.md)
- [F61: audit the endpoint-only point prediction on the same windows](F61.md)

## Data attribution and use

The P01 and P04 calibration inputs are from [PedROAM, released by the Intelligent Positioning and Navigation Laboratory at The Hong Kong Polytechnic University](https://github.com/IPNL-POLYU/PedROAM-Dataset). This release publishes aggregate research outputs and analysis code only. It does not redistribute third-party sensor logs, route coordinates, per-window predictions, or model weights and does not grant others rights in the source data. Obtain any raw inputs separately from their publishers under the applicable terms. The report does not treat permission to use the data as verification of the P02 logger alignment; P02 was not used in the reported calibration.

## Reproduction

Run Python with NumPy and PyTorch 2.8.0+cpu from the repository root, using the archived model/training recipe at `e85668041b931d6de3490edcd2bc5f4bec13f5f0`. Numerical outputs are in [results/pedroam_calibration](../../results/pedroam_calibration/), and adapters are in [scripts/pedroam_calibration](../../scripts/pedroam_calibration/). The source archive digests and member fingerprints are verified by the corresponding scripts and published manifests. Keep the dataset files in a separate, non-versioned data directory. Quote shell paths as necessary.

1. **F37/F47:** use the Vienna April named members from [F04](../round16_vienna_real_scores.md), the [ULISS release and readme](../round17_uliss_external.md), and the [P04](https://github.com/IPNL-POLYU/PedROAM-Dataset#session-0423-pm-2026) and [P01](https://github.com/IPNL-POLYU/PedROAM-Dataset#session-0421-am-2026) author archives. In the data directory place `vienna/`, `uliss.7z`, `uliss-readme.txt`, and a copy of `f37_grouped.csv`. Use `python scripts/pedroam_calibration/extract_s1.py DATA/uliss.7z DATA/uliss-s1`. Run `PYTHONPATH=. python scripts/pedroam_calibration/pmsd_f47_calibration_only.py --data DATA --p04 P04.zip --p01 P01.zip --p01-audit results/pedroam_calibration/F46_P01_aggregate.json`. It reconstructs all three pads. The published F46 JSON wraps the participant audit under `p01`; the adapter accepts that form.
2. **F44/F45/F46:** the individual notes link the exact companions and call forms. F46 uses the already published F35/F36 scripts.
3. **F48:** extract only `S2` with `python scripts/pedroam_calibration/extract_s2.py DATA/uliss.7z DATA/uliss-s2`. Add Vienna and [Tampere](../pmsd_tampere_shared_support.md) named members and manifests at `DATA/vienna/` and `DATA/tampere/`. Copy released `F47_three_block_calibration.json` and `f37_grouped.csv` into `DATA/`. Run `PYTHONPATH=. python scripts/pedroam_calibration/pmsd_f48_fixed_holdouts.py DATA` and run `summarize_f48.py` in the CSV output directory. No PedROAM raw file is required for F48. Keep the released F47 JSON bytes unchanged for the SHA-256 pin.
4. F39–F43 include the archived grouped diagnostics. The release verifier checks the aggregates; it does not recreate the original historical per-window diagnostic intermediates from those aggregates.

Verify the publication files with `sha256sum -c results/pedroam_calibration/SHA256SUMS` from the repository root.
