# ms-skope

This repository enables reproduction of figures, tables and benchmarks from the Skope manuscript.

Use [uv](https://docs.astral.sh/uv/getting-started/installation/) to regenerate figures and tables from archived measurements into `figures-paper/`:

```bash
scripts/reproduce.sh figures
```

Optionally repeat all measurements from scratch, saving to a new directory inside `results/`. This needs macOS (arm64) or Linux (x86-64), rustup, 150GB of disk and 64GB of RAM:

```bash
scripts/reproduce.sh
```
