# JUPITER proof package

This package contains the two RCS42 objectives for the JUPITER model. The new total-time claim concerns `sl-rcs42-J-total`. The included exchange proof can also be checked independently. Read [README.md](README.md) for the scores, scope and credits.

Extract this ZIP into a fresh directory. From the directory containing this file, use Python 3.10 or later and NumPy, with assertions enabled.

```text
python -I -B restore.py
python -I -B verify_total.py
```

The first command uses only the standard library. It reassembles the price trees and the 201 other compressed data files. The table in `packed/index.json` pins the original SHA-256 digests of all programs, documents, official data and witness files, and of the decompressed bytes of every mathematical certificate. Restoration checks those digests, then writes the local manifest used by the verifier. Compression levels can change the bytes on disk. All integer prices, tree branches and the original verification code are preserved.

The second command performs the complete proof replay. A successful restoration alone verifies data integrity. For optimality, wait for the final `PASS JUPITER global total-time optimum` line and zero exit code. There is no network access or solver dependency.

Prepared by @dsouvage with OpenAI Codex assistance. The original proof work is offered under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Prior work and the official files retain the credits and licenses in [exchange.md](exchange.md), [LICENSE](simlayout/qarena-simlayout/LICENSE) and [NOTICE](simlayout/qarena-simlayout/NOTICE).
