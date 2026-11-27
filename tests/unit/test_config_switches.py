import pytest

from utilities import on_off


@pytest.mark.parametrize("value, expected", [
    ("on", "on"), ("off", "off"), ("ON", "on"), (True, "on"), (False, "off"),
    ("true", "on"), ("false", "off"), ("yes", "on"), ("no", "off"), ("1", "on"), ("0", "off"),
])
def test_accepted_values(value, expected):
    assert on_off(value, "key") == expected


def test_other_values_are_refused():
    with pytest.raises(ValueError, match="umi"):
        on_off("maybe", "umi")
