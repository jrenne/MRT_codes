# Inflation and Growth Risk: Balancing the Scales with Surveys

Sarah Mouabbi, Jean-Paul Renne, and Adrien Tschopp

The **current paper's replication package** is in [`replication/`](replication/README.md).
It is self-contained: data vintages, the retained 22-parameter model without z5,
publication code, numerical replay, and the paper's active LaTeX sources.

All data used in the paper are publicly available; no restricted-access data are required.

```sh
cd replication
python3 -m pip install -r requirements.txt
python3 reproduce.py
```

See the [replication instructions](replication/README.md) for numerical replay,
conditional inference, optional re-estimation, and PDF compilation. The default
run regenerates the current paper's numerical figures and table sources from
saved results, without downloads or estimation.

The original files outside `replication/` are the historical research workspace.
In particular, the root `main.R` runs the earlier CPI specification and is not
the entry point for the current GDP-deflator paper.
