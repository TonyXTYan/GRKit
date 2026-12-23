"""E4. Why the rounding direction of an arrival time is a causality question, not a detail.
A signal relayed through stations each 0.4 ticks of light-time apart. Station k re-emits the moment it
receives. With arrival rounded to the nearest tick, every hop rounds to 0 and the signal crosses any distance
in zero ticks: rounding has made it infinitely faster than light. With arrival rounded up (decide "arrived by
tick n" only when the true arrival <= n), the relayed signal is never earlier than direct light."""
from fractions import Fraction as Q
import math
hop = Q(2, 5)     # 0.4 ticks of light travel per hop
for n_hops in (1, 10, 1000):
    direct = hop*n_hops
    t_near = 0; t_ceil = 0
    for _ in range(n_hops):
        t_near = round(t_near + hop)          # Python round: to nearest, ties to even
        t_ceil = math.ceil(t_ceil + hop)
    print(f"{n_hops:5d} hops: true light time {float(direct):7.1f}; nearest-rounded relay arrives at tick {t_near:4d}"
          f" (direct light rounded up: {math.ceil(direct)}); ceil relay arrives at {t_ceil}")
