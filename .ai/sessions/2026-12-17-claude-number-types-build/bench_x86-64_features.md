# grkit-prec benchmark

target: x86_64-linux

## Cost per operation (ns)

| type | add | mul | div | sqrt | ln |
|---|---|---|---|---|---|
| f32 | 0.8 | 0.8 | 1.0 | 1.3 | 4.9 |
| f64 | 1.0 | 0.4 | 1.1 | 1.9 | 8.0 |
| dd | 3.7 | 3.2 | 24.0 | 6.4 | 292.1 |
| iv64 | 2.4 | 3.4 | 5.5 | 3.1 | 17.8 |
| bigf128 | 16.1 | 21.1 | 107.2 | 199.2 | 3511.9 |
| ball128 | 15.8 | 20.1 | 107.0 | 199.0 | 3685.2 |
| ball256 | 29.7 | 36.3 | 256.0 | 566.2 | 8255.5 |
| ball512 | 60.2 | 49.2 | 732.5 | 1887.6 | 28344.1 |
| mpfr128 | 42.0 | 288.1 | 335.4 | 154.2 | 2820.2 |
| mpfr512 | 54.0 | 647.0 | 1021.7 | 366.5 | 8208.3 |
| arb128 | 25.5 | 18.4 | 43.8 | 88.7 | 193.6 |
| arb512 | 21.2 | 18.5 | 69.2 | 176.4 | 795.3 |

## Schwarzschild arrival: has the light arrived by tick n?

Hard sets: r2 has F fractional bits; the value sits this far from the tick (ticks, median): F=30: 6e-4; F=50: 5e-10; F=70: 5e-16; F=90: 4e-22; F=110: 4e-28; 

| type | easy ns | easy decided | easy wrong | F=30 ns | F=30 decided | F=30 wrong | F=50 ns | F=50 decided | F=50 wrong | F=70 ns | F=70 decided | F=70 wrong | F=90 ns | F=90 decided | F=90 wrong | F=110 ns | F=110 decided | F=110 wrong |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| f32 | 33 | 100% | 6 | 22 | 100% | 10 | 18 | 100% | 10 | 20 | 100% | 10 | 20 | 100% | 10 | 20 | 100% | 10 |
| f64 | 16 | 100% | 0 | 18 | 100% | 0 | 18 | 100% | 10 | 22 | 100% | 10 | 22 | 100% | 10 | 21 | 100% | 10 |
| dd | 438 | 100% | 0 | 417 | 100% | 0 | 428 | 100% | 0 | 432 | 100% | 0 | 425 | 100% | 0 | 447 | 100% | 10 |
| bigf128 | 4480 | 100% | 0 | 4358 | 100% | 0 | 4349 | 100% | 0 | 4385 | 100% | 0 | 4382 | 100% | 0 | 4388 | 100% | 0 |
| iv64 | 116 | 100% | 0 | 110 | 100% | 0 | 109 | 0% | 0 | 109 | 0% | 0 | 109 | 0% | 0 | 107 | 0% | 0 |
| ball128 | 4451 | 100% | 0 | 4368 | 100% | 0 | 4364 | 100% | 0 | 4379 | 100% | 0 | 6138 | 100% | 0 | 4462 | 100% | 0 |
| ball256 | 11237 | 100% | 0 | 10913 | 100% | 0 | 11660 | 100% | 0 | 11057 | 100% | 0 | 10927 | 100% | 0 | 11000 | 100% | 0 |
| ball512 | 39314 | 100% | 0 | 38881 | 100% | 0 | 39937 | 100% | 0 | 39602 | 100% | 0 | 39001 | 100% | 0 | 40716 | 100% | 0 |
| mpfr128 | 5632 | 100% | 0 | 5485 | 100% | 0 | 5506 | 100% | 0 | 6256 | 100% | 0 | 5550 | 100% | 0 | 5482 | 100% | 0 |
| mpfr512 | 13334 | 100% | 0 | 14000 | 100% | 0 | 12907 | 100% | 0 | 12780 | 100% | 0 | 13767 | 100% | 0 | 13137 | 100% | 0 |
| arb128 | 725 | 100% | 0 | 583 | 100% | 0 | 585 | 100% | 0 | 629 | 100% | 0 | 598 | 100% | 0 | 592 | 100% | 0 |
| arb512 | 1307 | 100% | 0 | 1294 | 100% | 0 | 1291 | 100% | 0 | 1312 | 100% | 0 | 1312 | 100% | 0 | 1307 | 100% | 0 |

Escalation (iv64 → ball128 → ball256 → ball512 → tie rule):

| set | ns per case | iv64 | ball128 | ball256 | ball512 | tie rule | wrong |
|---|---|---|---|---|---|---|---|
| easy | 116 | 2000 | 0 | 0 | 0 | 0 | 0 |
| F=30 | 131 | 20 | 0 | 0 | 0 | 0 | 0 |
| F=50 | 5035 | 0 | 20 | 0 | 0 | 0 | 0 |
| F=70 | 4626 | 0 | 20 | 0 | 0 | 0 | 0 |
| F=90 | 4865 | 0 | 20 | 0 | 0 | 0 | 0 |
| F=110 | 4546 | 0 | 20 | 0 | 0 | 0 | 0 |

## Kerr geodesic: a = 0.9, r in [6, 10], 60° inclination, RK4 in Mino time, h = 2^-7, 20000 steps (57 radial periods)

| type | ns/step | r error | t error | φ error | pr²−R | pz²−Z | steps certified |
|---|---|---|---|---|---|---|---|
| f32 | 33 | 2.2e-4 | 5.8e-6 | 1.4e-7 | 7.4e-5 | 7.7e-6 | – |
| f64 | 40 | 1.2e-13 | 3.8e-15 | 5.4e-15 | 1.2e-6 | 1.5e-7 | – |
| dd | 1669 | 3.7e-29 | 7.8e-31 | 3.7e-31 | 1.2e-6 | 1.5e-7 | – |
| bigf128 | 9237 | 1.2e-33 | 2.8e-36 | 2.7e-35 | 1.2e-6 | 1.5e-7 | – |
| bigf256 | 15923 | 3.5e-72 | 8.2e-75 | 8.0e-74 | 1.2e-6 | 1.5e-7 | – |
| bigf512 (reference) | 36616 | 0 | 0 | 0 | 1.2e-6 | 1.5e-7 | – |
| iv64 | 1180 | NaN | NaN | NaN | NaN | NaN | 100 |
| ball128 | 9679 | 1.2e-33 | NaN | NaN | 1.2e-6 | 1.5e-7 | 350 |
| ball256 | 13637 | 3.5e-72 | NaN | NaN | 1.2e-6 | 1.5e-7 | 800 |
| ball512 | 27957 | 0.0e0 | NaN | NaN | 1.2e-6 | 1.5e-7 | 1675 |
| mpfr128 | 44806 | NaN | NaN | NaN | NaN | NaN | 350 |
| mpfr512 | 74625 | NaN | NaN | NaN | NaN | NaN | 1675 |
| arb128 | 135063 | 6.9e-18 | NaN | NaN | 1.2e-6 | 1.5e-7 | 350 |
| arb512 | 98003 | 6.9e-18 | NaN | NaN | 1.2e-6 | 1.5e-7 | 1675 |

Errors are relative to the 512-bit big float run with the same steps, so they measure arithmetic, not RK4 truncation (the constraint columns show the truncation: the same for every type with enough bits). A NaN error means the type lost the value. MPFR and Arb rows are read out through f64, so their errors cannot show below about 1e-17. "Steps certified" is how long every radius stays below 1e-6 of its value.


## Positions: start at 1e20, add 1e-3 10000000 times

| type | ns/step | absolute error |
|---|---|---|
| f64 | 2.09 | 1.00e4 |
| dd | 6.10 | 1.58e-6 |
| cell (i128 + f64) | 2.57 | 1.58e-6 |
| fixed (256-bit, 128 frac) | 7.32 | 0.00e0 |

determinism hash (pure-Rust results): d17d40a16605689b
