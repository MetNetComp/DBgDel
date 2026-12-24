from pathlib import Path

import pytest
from scipy.io import loadmat

from dbgdel import evaluate, intersect, load_model, search
from dbgdel.model import parse_rule


@pytest.mark.parametrize(
    "name,target,file,gr,pr",
    [
        (
            "iMM904",
            "pnto__R_c",
            "pantothenate",
            0.11759843664638313,
            0.10256935640215678,
        ),
        ("iMM904", "succ_e", "succinate", 0.12154535543247671, 7.578760261715017),
        ("iML1515", "btn_c", "biotin", 0.1492874849896256, 0.1313236472770809),
        ("iML1515", "ribflv_c", "riboflavin", 0.12119209236482065, 0.11993957209021933),
    ],
)
def test_archived_strategies(name, target, file, gr, pr):
    path = Path(__file__).parent / "reference" / f"{file}_Strategy.mat"
    flags = loadmat(path, simplify_cells=True)["gvalue"]
    model = load_model(name)
    assert set(flags[:, 0]) == set(model.genes)
    rates = evaluate(model, target, [g for g, v in flags if not v])
    assert rates["growth"] == pytest.approx(gr, abs=1e-7)
    assert rates["min_production"] == pytest.approx(pr, abs=1e-7)


def test_pools():
    m = load_model()
    assert len(m.pool) == 23
    assert len(intersect()) == 11
    m.check_pool(intersect())
    with pytest.raises(ValueError, match="Unknown genes"):
        search(m, "succ_e", pool={"other"})
    with pytest.raises(ValueError, match="Unknown metabolite"):
        search(m, "missing")
    with pytest.raises(ValueError, match="positive"):
        search(m, "succ_e", min_growth=float("nan"))


@pytest.mark.parametrize("rule", ["X or Y", "X or", "(X", "X X", "X()"])
def test_bad_rules(rule):
    with pytest.raises(ValueError):
        parse_rule(rule, {"X": 0})
