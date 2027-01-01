# The three minimum-128 models at 624

For the three [weight-624 classes](nine624.md) A,B,C write T=zab+uQ+zuL. The pairs (Q,L) are respectively

    (cd+ef+gh,1),    (ab+cd+ef+gh,i),    (ac+bd+ef+gh,i).

All three are excluded by the seven section comparisons alone. Use [the phase cover and seven cuts at 608](phase608.md) with the same order of coordinates, z,u,a,b,c,… from the low bit. The core dimensions are 10,11,11. The [generator](check_phase608.cpp) first tests the defect inequality at d₀=268 and d₁=36. This is a relaxation since the new basic defect is 7·624/16=273 and the zero contributes at least one. The [driver](check_phase624.py) uses

    d₀ ≥ 274+3b/4,    144 ≤ e ≤ S(1024+d₀/2)/32−128−4d₀,

where S sums the indicated number of largest absolute Walsh coefficients of the phase sign. The right side is nonincreasing in even d₀ because the 1025th magnitude is at most 64 by Parseval. The driver scans even d₀ from 274 to 698 and checks failure by the endpoint.

At u=0 the residue is zab. The seven nonzero masks on z,a,b give seven cuts, fixing u and the mask, each with one inactive nine-flat omitting the active triple. For each bound on e the [joint section tests](phase576.md) give a minimum B weight on each flat. The maximum of these minima and their sum divided by four are both lower bounds on b since each inactive point at u=0 occurs four times. No phase meets these bounds even without using the additional unused-coordinate moment.

| Class | Phase cover | Generator test | Defect test | Joint section tests |
|---|---:|---:|---:|---:|
| A |4379|4148|4119|0|
| B |4860|4763|4755|0|
| C |27178|26729|26689|0|

The counts allow repeated representatives. Run with GNU C++17, Python 3.10 or later, NumPy 2 and assertions enabled.

    mkdir -p /tmp/phase624
    g++ -O3 -std=c++17 -march=native check_phase608.cpp -o /tmp/phase624/generate
    g++ -O3 -std=c++17 -march=native -fPIC -shared phase576bounds.cpp -o /tmp/phase624/cost.so
    python3 check_phase624.py /tmp/phase624/generate /tmp/phase624/cost.so /tmp/phase624
