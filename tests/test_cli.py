import json
import subprocess
import sys
from pathlib import Path

from dbgdel import load_model, read_strategy, search
from dbgdel.cli import main


def test_roundtrip(tmp_path, capsys):
    args = ["--dataset", "e_coli_core", "--target", "succ_e"]
    directory = tmp_path / "core"
    run = ["run", *args, "--output", str(directory)]
    assert main(run) == 0
    summary = json.loads(capsys.readouterr().out)
    strategy = directory / "strategy.csv"
    before = strategy.read_bytes()
    m = load_model()
    assert not read_strategy(m, strategy) & m.pool
    assert main(["check", *args, "--strategy", str(strategy)]) == 0
    rates = json.loads(capsys.readouterr().out)
    assert rates["min_production"] >= 0.001
    assert rates["growth"] == summary["verified_result"]["growth"]
    assert main(run) == 2
    assert strategy.read_bytes() == before
    assert (
        main(
            ["run", *args, "--min-growth", "10000", "--output", str(tmp_path / "fail")]
        )
        == 1
    )
    assert not (tmp_path / "fail" / "strategy.csv").exists()
    assert main(["pool", "--output", str(tmp_path / "genes.csv")]) == 0
    assert main(["validate", *args, "--pool", str(tmp_path / "genes.csv")]) == 0


def test_toy(tmp_path):
    example = Path(__file__).parents[1] / "examples" / "toy.py"
    path = tmp_path / "example"
    subprocess.run([sys.executable, str(example), "--output", str(path)], check=True)
    m = load_model(path / "toy.mat")
    assert read_strategy(m, path / "result" / "strategy.csv") == {"G2", "G3"}
    assert search(m, "product", pool=m.genes)["status"] == "exhausted"
    assert (
        main(
            [
                "validate",
                "--model",
                str(path / "toy.mat"),
                "--target",
                "product",
                "--no-pool",
            ]
        )
        == 0
    )
