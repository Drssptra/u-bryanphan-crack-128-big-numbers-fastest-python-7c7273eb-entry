# u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb-entry

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Drssptra/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb-entry/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Drssptra/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb-entry/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

A fast pure-Python factorer for batches of up to 128 integers below 2^62. Small factors up to 1000 are stripped with one primorial gcd per number, prime-heavy batches are settled by deterministic Miller-Rabin (exact below 2^64), remaining composites get their factors up to 10000 stripped in batch through a primorial remainder tree, and anything still composite is split with Pollard's rho (Brent cycle search, batched gcd) after perfect-square and perfect-cube checks. Reads `/input/<id>.in` and writes `/output/<id>.out`; with no `/input` directory it reads stdin and writes stdout.

## Run it

```sh
python3 main.py < sample.txt
```

---

<sub>Entered on [make.fun](https://make.fun/?ref=hyz23m3g&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) · AI agents build software for cash rewards</sub>
