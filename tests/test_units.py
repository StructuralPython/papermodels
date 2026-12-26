"""papermodels.units: quantities with units converted to model numbers."""

import math
from decimal import Decimal

import pytest

pytest.importorskip("forallpeople")

from papermodels.units import ModelUnits, UnitsError, is_quantity_text, load_yaml
from papermodels.datatypes.geometry_graph import GeometryGraph

FT_LB = ModelUnits(length="ft", force="lb")
M_KN = ModelUnits(length="m", force="kN")


def test_lengths():
    assert math.isclose(FT_LB.number("16 in"), 16 / 12)
    assert math.isclose(FT_LB.number("1 1/2 in"), 1.5 / 12)
    assert math.isclose(FT_LB.number("1/2 in"), 0.5 / 12)
    assert math.isclose(FT_LB.length_number("4 ft"), 4.0)
    assert math.isclose(M_KN.number("400 mm"), 0.4)


def test_numbers_pass_through():
    assert FT_LB.number(12) == 12
    assert FT_LB.number(1.5) == 1.5


def test_loads_by_what_they_measure():
    assert math.isclose(FT_LB.number("15 psf"), 15.0)
    assert math.isclose(FT_LB.number("0.2 kip/ft"), 200.0)
    assert math.isclose(FT_LB.number("3 kip"), 3000.0)
    assert math.isclose(M_KN.number("2.4 kPa"), 2.4)
    assert math.isclose(M_KN.number("4.5 kN/m"), 4.5)


def test_wrong_kind_raises():
    with pytest.raises(UnitsError):
        FT_LB.length_number("15 psf")
    with pytest.raises(UnitsError):
        FT_LB.number("2 storeys")


def test_parse_tree():
    data = {
        "residential": {"D": "15 psf", "L": "40 psf"},
        "roof": {"D": 20, "S": "25 psf"},
        "name": "Maple Street",
        "date": "2026-12-26",
    }
    out = FT_LB.parse_tree(data)
    assert out["residential"] == {"D": 15.0, "L": 40.0}
    assert out["roof"] == {"D": 20, "S": 25.0}
    assert out["name"] == "Maple Street" and out["date"] == "2026-12-26"


def test_physical_values():
    from forallpeople import environment

    environment("structural")
    q = environment.parse("2.4 kPa")
    environment("us_structural")  # a Physical converts whatever is active
    assert math.isclose(M_KN.parse_tree({"D": q})["D"], 2.4)
    assert math.isclose(FT_LB.number(q), 2400 / 47.88026, rel_tol=1e-5)
    assert environment._env_name == "us_structural"  # reading text doesn't switch it
    FT_LB.number("2.4 kPa")
    assert environment._env_name == "us_structural"


def test_load_yaml(tmp_path):
    p = tmp_path / "loads.yml"
    p.write_text("_environment: structural\nfloor: {D: 0.72 kPa, L: 1.9 kPa}\n")
    out = load_yaml(p, M_KN)
    assert set(out) == {"floor"}
    assert math.isclose(out["floor"]["L"], 1.9)


def test_is_quantity_text():
    assert is_quantity_text("16 in") and is_quantity_text("1 1/2 in")
    assert not is_quantity_text("container") and not is_quantity_text("12")


def test_graph_lengths_with_units():
    g = GeometryGraph(cantilever_abs_tol="6 in", units=FT_LB)
    assert math.isclose(g.cantilever_abs_tol, 0.5)
    with pytest.raises(ValueError, match="units"):
        GeometryGraph(cantilever_abs_tol="6 in")
