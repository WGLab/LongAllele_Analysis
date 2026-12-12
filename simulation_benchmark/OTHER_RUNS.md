# Other simulation runs

Complete steps 1–5 of the [main instructions](README.md) first. The additional arms reuse the ASE gene manifest; ACTV also uses the `dnull` cell manifest.

Run each additional arm:

```bash
for arm in ase_scan astu actv; do
    python run.py truth --arm "$arm" || exit 1
    python run.py reads --arm "$arm" || exit 1
    python run.py align --arm "$arm" || exit 1
    python run.py assignments --arm "$arm" || exit 1
    python run.py longallele --arm "$arm" || exit 1
    python run.py longcallr --arm "$arm" || exit 1
    python run.py clair3rna --arm "$arm" || exit 1
    python run.py hapcut2 --arm "$arm" || exit 1
    python run.py isolaser --arm "$arm" || exit 1
done
```

These commands run bulk analysis of each dataset. Cell-type-specific evaluation is not connected to this entry point.

To process only one dataset after truth generation, add `--run`, for example:

```bash
python run.py reads --arm ase --run a10
```

To inspect commands without running them, add `--plan`:

```bash
python run.py all --arm ase --plan
```

All generated files are written under `work_dir` in `settings.json`; executed commands are recorded in `commands.log` there.
