"""A check that fails, or that tests nothing, must stop with an error."""
import pytest

from camde import checks


@pytest.mark.parametrize("criteria", [
    [],                                                       # nothing was tested
    [checks.at_most("too large", 2.0, 1.0, "m")],
    [checks.at_most("not a number", float("nan"), 1.0, "m")],
    [checks.at_most("fine", 0.5, 1.0, "m"), checks.second_order("does not converge", [1.0, 1.0])],
])
def test_failure_stops_with_an_error(criteria):
    with pytest.raises(SystemExit) as stop:
        checks.finish(criteria)
    assert stop.value.code == 1


def test_success_does_not_stop():
    checks.finish([checks.at_most("fine", 0.5, 1.0, "m"), checks.second_order("converges", [4.0, 1.0])])
