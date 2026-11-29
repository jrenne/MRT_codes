# Inflation and Growth Risk: Balancing the Scales with Surveys

Sarah Mouabbi, Jean-Paul Renne, and Adrien Tschopp

The **replication package** is in [`replication/`](replication/README.md).
It contains the data vintages, estimated model, publication code, numerical
replay, and LaTeX sources needed to reproduce the paper.

All data used in the paper are publicly available; no restricted-access data are required.

```sh
cd replication
python3 -m pip install -r requirements.txt
python3 reproduce.py
```

See the [replication instructions](replication/README.md) for numerical replay,
conditional inference, optional re-estimation, and PDF compilation. The default
run regenerates the paper's numerical figures and table sources from
saved results, without downloads or estimation.

Use `replication/reproduce.py` as the entry point for reproducing the paper.
