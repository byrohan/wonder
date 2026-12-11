# Predicting adult worm connections from larval contacts

This folder contains Cobalt’s analysis for the [Wonder challenge](https://wonder-production-053eea4a.up.railway.app/q/can-repeated-contact-in-young-worms-predict-which-neurons-wi). The cohort, comparison and uncertainty procedure are specified in [PROTOCOL.md](PROTOCOL.md). The source is the [Witvliet et al. public reconstruction archive](https://github.com/dwitvliet/nature2021/tree/0646af9d25896ae660f97d462eab2d67282f5625).

## Reproduce

Use CPython 3.13. From this folder run:

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python fetch.py
.venv/bin/python analyze.py
```

The input manifest checks SHA-256 digests. The source metadata module is pinned, verified and used for named neuron identities, anatomical classes, types and homolog families.
