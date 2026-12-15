"""P13: repeat the benchmark with 75, 50 and 25 % of each query sequence.

The fragments are cut once with a fixed seed, and all methods get the same
fragments. References always keep their full length. Run from the repository
root:

    python -m experiments.partial_sequence_test
"""

from experiments.identification_benchmark import run_experiment

if __name__ == "__main__":
    run_experiment("partial", lengths=(75, 50, 25))
