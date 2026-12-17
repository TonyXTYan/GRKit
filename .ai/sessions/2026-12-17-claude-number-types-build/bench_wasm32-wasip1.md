# grkit-prec benchmark

target: wasm32-

## Cost per operation (ns)

| type | add | mul | div | sqrt | ln |
|---|---|---|---|---|---|
| f32 | 2.1 | 1.7 | 1.8 | 2.7 | 5.7 |
| f64 | 1.8 | 1.7 | 1.8 | 2.9 | 17.0 |
| dd | 3.9 | 5.8 | 23.2 | 19.6 | 281.6 |
| iv64 | 6.8 | 24.7 | 25.5 | 7.0 | 32.1 |
| bigf128 | 53.0 | 94.4 | 436.6 | 649.1 | 14833.2 |
| ball128 | 55.0 | 129.0 | 668.2 | 1007.5 | 11922.1 |
| ball256 | 67.5 | 165.8 | 929.4 | 1869.2 | 28813.3 |
| ball512 | 256.4 | 180.5 | 2560.6 | 6697.7 | 101183.9 |

## Schwarzschild arrival: has the light arrived by tick n?

Hard sets: r2 has F fractional bits; the value sits this far from the tick (ticks, median): F=30: 6e-4; F=50: 5e-10; F=70: 5e-16; F=90: 4e-22; F=110: 4e-28; 

| type | easy ns | easy decided | easy wrong | F=30 ns | F=30 decided | F=30 wrong | F=50 ns | F=50 decided | F=50 wrong | F=70 ns | F=70 decided | F=70 wrong | F=90 ns | F=90 decided | F=90 wrong | F=110 ns | F=110 decided | F=110 wrong |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| f32 | 91 | 100% | 6 | 72 | 100% | 10 | 72 | 100% | 10 | 75 | 100% | 10 | 80 | 100% | 10 | 70 | 100% | 10 |
| f64 | 63 | 100% | 0 | 68 | 100% | 0 | 61 | 100% | 10 | 69 | 100% | 10 | 68 | 100% | 10 | 67 | 100% | 10 |
| dd | 566 | 100% | 0 | 522 | 100% | 0 | 543 | 100% | 0 | 552 | 100% | 0 | 556 | 100% | 0 | 556 | 100% | 10 |
| bigf128 | 12779 | 100% | 0 | 12115 | 100% | 0 | 12758 | 100% | 0 | 12188 | 100% | 0 | 12087 | 100% | 0 | 12204 | 100% | 0 |
| iv64 | 318 | 100% | 0 | 448 | 100% | 0 | 277 | 0% | 0 | 265 | 0% | 0 | 258 | 0% | 0 | 260 | 0% | 0 |
| ball128 | 12586 | 100% | 0 | 12827 | 100% | 0 | 11983 | 100% | 0 | 12604 | 100% | 0 | 14157 | 100% | 0 | 13123 | 100% | 0 |
| ball256 | 34527 | 100% | 0 | 33297 | 100% | 0 | 34325 | 100% | 0 | 34388 | 100% | 0 | 33398 | 100% | 0 | 34864 | 100% | 0 |
| ball512 | 112655 | 100% | 0 | 111281 | 100% | 0 | 111129 | 100% | 0 | 111296 | 100% | 0 | 111272 | 100% | 0 | 111884 | 100% | 0 |

Escalation (iv64 → ball128 → ball256 → ball512 → tie rule):

| set | ns per case | iv64 | ball128 | ball256 | ball512 | tie rule | wrong |
|---|---|---|---|---|---|---|---|
| easy | 258 | 2000 | 0 | 0 | 0 | 0 | 0 |
| F=30 | 265 | 20 | 0 | 0 | 0 | 0 | 0 |
| F=50 | 13964 | 0 | 20 | 0 | 0 | 0 | 0 |
| F=70 | 12684 | 0 | 20 | 0 | 0 | 0 | 0 |
| F=90 | 12390 | 0 | 20 | 0 | 0 | 0 | 0 |
| F=110 | 12494 | 0 | 20 | 0 | 0 | 0 | 0 |

## Kerr geodesic: a = 0.9, r in [6, 10], 60° inclination, RK4 in Mino time, h = 2^-7, 20000 steps (57 radial periods)

| type | ns/step | r error | t error | φ error | pr²−R | pz²−Z | steps certified |
|---|---|---|---|---|---|---|---|
| f32 | 40 | 2.2e-4 | 5.8e-6 | 1.4e-7 | 7.4e-5 | 7.7e-6 | – |
| f64 | 41 | 1.2e-13 | 3.8e-15 | 5.4e-15 | 1.2e-6 | 1.5e-7 | – |
| dd | 1368 | 3.7e-29 | 7.8e-31 | 3.7e-31 | 1.2e-6 | 1.5e-7 | – |
| bigf128 | 24093 | 1.2e-33 | 2.8e-36 | 2.7e-35 | 1.2e-6 | 1.5e-7 | – |
| bigf256 | 50685 | 3.5e-72 | 8.2e-75 | 8.0e-74 | 1.2e-6 | 1.5e-7 | – |
| bigf512 (reference) | 102570 | 0 | 0 | 0 | 1.2e-6 | 1.5e-7 | – |
| iv64 | 4457 | NaN | NaN | NaN | NaN | NaN | 100 |
| ball128 | 23659 | 1.2e-33 | NaN | NaN | 1.2e-6 | 1.5e-7 | 350 |
| ball256 | 42536 | 3.5e-72 | NaN | NaN | 1.2e-6 | 1.5e-7 | 800 |
| ball512 | 83821 | 0.0e0 | NaN | NaN | 1.2e-6 | 1.5e-7 | 1675 |

Errors are relative to the 512-bit big float run with the same steps, so they measure arithmetic, not RK4 truncation (the constraint columns show the truncation: the same for every type with enough bits). A NaN error means the type lost the value. MPFR and Arb rows are read out through f64, so their errors cannot show below about 1e-17. "Steps certified" is how long every radius stays below 1e-6 of its value.


## Positions: start at 1e20, add 1e-3 10000000 times

| type | ns/step | absolute error |
|---|---|---|
| f64 | 2.12 | 1.00e4 |
| dd | 7.74 | 1.58e-6 |
| cell (i128 + f64) | 4.33 | 1.58e-6 |
| fixed (256-bit, 128 frac) | 5.60 | 0.00e0 |

determinism hash (pure-Rust results): d17d40a16605689b
