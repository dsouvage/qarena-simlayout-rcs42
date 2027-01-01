QArena verifier bundle: simlayout

Requirements: Python 3.10 or newer, standard library only.

Check the included example (an accepted file):
  python3 -I verifiers/run_one.py simlayout sl-rcs42-J example/sl-rcs42-J.json

Check your own file:
  python3 -I verifiers/run_one.py simlayout <instance> my_file.json

Instances are in instances/simlayout/. The output is one line of JSON with status accepted, rejected or error.
Verifier version 1bdaa16d61e9. Source: https://qarena.ai/verifiers/

License: the Apache License 2.0 (LICENSE), except for the imported files that NOTICE names with their own license.
