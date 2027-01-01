# Exact Frontier exchange and total-time optima

The [included schedule](frontier-optimum.json) attains both QArena optima for the pinned 42-wire random circuit. The exchange objective minimizes communication first and uses kernel time to break ties. The total-time objective minimizes their sum, allowing more expensive exchanges. The total-time objective also breaks ties by kernel time. The same witness minimizes both objectives, including both tie breaks.

| Quantity | Exact model seconds | Decimal approximation |
|---|---:|---:|
| Minimum communication on `sl-rcs42-F` | 3289893879 / 390625000 | 8.422128330240 |
| Minimum kernel at that communication | 4578131763293 / 1496875000000 | 3.058459633098 |
| Minimum total on `sl-rcs42-F-total` | 17185005107621 / 1496875000000 | 11.480587963338 |
| Minimum kernel at the optimal total | 4578131763293 / 1496875000000 | 3.058459633098 |

The witness has SHA-256 `667f859fe8f3d66e46188e17165eec4721b4f92e6fbae22826d82b33586bb733`. It uses three exchanges and 67 kernels. The two official checks run locally. Public entry numbers are pending until the submission window beginning 2026-12-31 00:00 UTC.

## Replay

Extract the whole archive. Run the desired command from this directory using 64-bit Python with NumPy installed. Keep assertions enabled.

```text
python -I -B verify.py --witness
python -I -B verify.py
python -I -B verify_total.py --extension
python -I -B verify_total.py
```

The first command checks the manifest, reconstructs the witness and runs both official checks. The second proves the exchange optimum. The third checks the additional total-time argument conditional on the exchange result. The last command checks both results in full. Allow several minutes with Python 3.12.10 and NumPy 2.6.0 on the Windows test machine. Look for the final `PASS Frontier total-time optimum` message.

The proof uses integer certificates and finite exhaustive checks. No optimization software or network access is required. The argument has no proof-assistant formalization.

## Guide and provenance

Read the [exchange proof](proof.md) first and the [total-time extension](total-proof.md) second. The [exchange record](exchange.md) documents the witness construction, the terms of the [QArena SimLayout](https://qarena.ai/b/simlayout) data and the earlier exchange-only result. Its open question on total time is settled by the extension in this package.

The starting Frontier result was [dsouvage #80](https://qarena.ai/b/simlayout/s/80), adapted from [clearspring3 #76](https://qarena.ai/b/simlayout/s/76). The search also used a local JUPITER solution from reviewing [dsouvage #83](https://qarena.ai/b/simlayout/s/83). These public submissions have [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) licenses. The new search optimized stage assignments and kernel partitions under the Frontier prices. The included official files retain their [license](simlayout/qarena-simlayout/LICENSE) and [notice](simlayout/qarena-simlayout/NOTICE).
