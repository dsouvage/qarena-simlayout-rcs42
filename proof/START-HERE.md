# QArena RCS42 proofs for @dsouvage

Extract all three ZIPs into the same empty folder. They are ordinary archives with disjoint file sets. The second and third ZIPs contain only supporting tables. The two directories below should be siblings. Each contains a separate proof and replay instructions.

## Frontier

[Exchange #84](https://qarena.ai/b/simlayout/s/84) and [total #86](https://qarena.ai/b/simlayout/s/86) use the same witness. Read [README.md](frontier-complete/README.md) and run the following command inside frontier-complete using 64-bit Python 3.10 or later and NumPy.

~~~text
python -I -B verify_total.py
~~~

## JUPITER

[Total #85](https://qarena.ai/b/simlayout/s/85) is the only JUPITER entry in this request. The supporting proof also bounds the communication objective. Read [0-START.md](jupiter-complete/0-START.md) and run these commands inside jupiter-complete.

~~~text
python -I -B restore.py
python -I -B verify_total.py
~~~

The official board bundle is 1bdaa16d61e9. All three server receipts list f76c102f3ba9. The original README files predate the upload. The submission numbers above are current.

These schedules follow dsouvage #80 and #83 and clearspring3 #76. The work used OpenAI Codex. The original proof material is offered under CC BY 4.0. Prior work and QArena files retain their original licenses, attribution and notices.
