# Isolating irreducible characters by a single class sum

Partial results on [Hjalmar Rosengren’s MathOverflow question](https://mathoverflow.net/questions/343742). The [paper](https://github.com/PythonProgrammer77/symmetric-class-sums/blob/main/isolation.pdf) contains the proofs. They are proposals for independent review. The general question remains open.

* Every hook in every degree is isolated.
* One cycle with fixed points isolates each diagram whose tail has size at most exp(c √(log n log log n)) for any fixed c below 1 and all sufficiently large n. For c below 1/√2, one class isolates this entire family simultaneously. Tails of bounded Durfee rank admit polynomial size bounds.
* The finite certificates cover all 40,143,942 partitions from n = 0 through n = 72. At most 16 class sums suffice at each size on that range.

## Reproduce

Use a C++20 compiler with unsigned 128-bit integers and assertions enabled.

    g++ -O3 -std=c++20 -march=native verify.cpp -o verify
    ./verify 0 72

Compare with **verified.txt**. The upper and lower bounds are inclusive. The shorter run through 39 suffices for the finite cases of the hook theorem. **classes.txt** contains the class lists and coverage counts. The verification checks exact keys, column norms and the claimed counts. **scan.cpp** is the discovery code that produced the lists. Its output also includes candidates that were tested but did not improve coverage in the diagnostic count.

The source **proof.md** is also available as **isolation.tex**, which builds with two passes of pdflatex.
