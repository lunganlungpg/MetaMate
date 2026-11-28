# metamate (Python)

Robust, estimand-first sparse mating designs. Full guide, maths and examples:
https://github.com/lunganlungpg/MetaMate

```bash
pip install -e "python[plots]"      # from the repository root
```

```python
import metamate as mm
pd = mm.spread_over_envs(mm.kempthorne_curnow(8, 3), F=3, per_cross=2)
mm.estimability(pd, 8, 3)["estimable"]
print(mm.write_plan(pd))            # 1-based CSV, same format as the explorer and R
```
