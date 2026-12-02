
"""Independent examples and archived checks for the validation analysis."""
from itertools import combinations, permutations
import json
from pathlib import Path

import numpy as np
import pytest


ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(autouse=True)
def scripts(monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT/"scripts"))


def worked_game():
    # Synergy of 8 applies only when both a and b are free. The third is a dummy.
    players = ("a", "b", "c")
    values = [(s, 100 - 10*("a" in s) - 10*("b" in s) - 8*({"a","b"} <= set(s)))
              for size in range(4) for s in combinations(players, size)]
    return players, values


def test_shapley_efficiency_order_symmetry_and_dummy():
    from lat_release_attribution import shapley

    players, values = worked_game()
    expected = {"a": 14., "b": 14., "c": 0.}
    assert shapley(values, players) == expected
    assert shapley([(row[::-1], val) for row, val in values[::-1]], players[::-1]) == expected
    assert sum(expected.values()) == values[0][1] - values[-1][1]


@pytest.mark.parametrize("error", ("Duplicate", "Incomplete", "Invalid"))
def test_shapley_requires_each_coalition_once(error):
    from lat_release_attribution import shapley

    players, values = worked_game()
    if error == "Duplicate":
        values.append((("b", "a"), 90.))
    elif error == "Incomplete":
        values.pop(-1)
    else:
        values[-1] = (("a", "a"), 93.)
    with pytest.raises(ValueError, match=error):
        shapley(values, players)


def test_differential_sign_and_contrast_reversal():
    from lat_release_attribution import shapley

    c = [((), 110.), (("g",), 70.), (("h",), 108.), (("g","h"), 66.)]
    r = [((), 90.), (("g",), 89.), (("h",), 85.), (("g","h"), 80.)]
    left, right = [shapley(s, ("g","h")) for s in (c,r)]
    # Average the gains along the two possible orders separately for each fit.
    assert left == {"g": 41., "h": 3.}
    assert right == {"g": 3., "h": 7.}
    assert left["g"] - right["g"] == 38.
    assert left["h"] - right["h"] == -4.
    assert sum(left.values()) - sum(right.values()) == (80.-66.) - (90.-110.)


def permutation_oracle(record, players):
    """Direct order enumeration, independent of the subset-weight implementation."""
    phi = {g: [] for g in players}
    for order in permutations(players):
        reached = set()
        dev = record["tied"]
        for gas in order:
            reached.add(gas)
            key = "+".join(g for g in players if g in reached)
            after = record[key]
            phi[gas].append(dev - after)
            dev = after
    return np.array([np.mean(phi[g]) for g in players])


@pytest.mark.parametrize(("epoch","expected"), [
    ("early",[104.5396753705,86.7031782344,172.8821489150]),
    ("late",[152.6896183735,93.5956513360,196.6048792239]),
])
def test_archived_attribution_oracle_and_optimizer(epoch, expected):
    from lat_release_attribution import GASES, shapley

    record = json.loads((ROOT/f"results/validation/attribution_{epoch}.json").read_text())
    models = {}
    for name, model in record["models"].items():
        costs = model["deviance_by_coalition"]
        parsed = [(k.split("+") if k!="tied" else (),d) for k,d in costs.items()]
        actual = shapley(parsed)
        models[name] = permutation_oracle(costs, GASES)
        np.testing.assert_allclose([actual[g] for g in GASES],models[name],atol=1e-10)
        np.testing.assert_allclose([model["shapley_improvement"][g] for g in GASES],models[name])
        assert len(model["coalition_optimizer"]) == 8
        for row in model["coalition_optimizer"].values():
            assert row["kkt"] < 2e-6
            assert not set(row["active"]) & set(row["inactive"])
    delta=models["conventional"] - models["radial"]
    np.testing.assert_allclose(delta, expected, atol=1e-7,rtol=0)
    close = record["paired_closure"]
    assert delta.sum() == pytest.approx(close["archived_four_band"]-close["archived_tied"],abs=1e-8)
    cov = np.array(record["conditional_poisson"]["covariance"])
    assert np.linalg.eigvalsh(cov).min() >= -1e-10
    assert np.sqrt(cov.sum()) == pytest.approx(record["conditional_poisson"]["total_sigma"])


def test_mask_zero_counts_and_plot_closure():
    from lat_release_attribution import validate_domain
    from plot_release_figures import early_fields

    counts = np.array([[[0,3,100]]])
    retained = np.array([[True,True,False]])
    bank = {"counts":counts,"retained":retained,"region_retained":retained}
    np.testing.assert_array_equal(validate_domain(bank,"retained",3,2),[True,True,False])
    bank["region_retained"]=np.array([[False,True,False]])
    with pytest.raises(ValueError,match="masks differ"):
        validate_domain(bank,"retained",3,2)
    folder = ROOT/"results/final/profiles/early"
    fields = early_fields(folder)
    with np.load(folder/"response_bank.npz") as archive:
        y = archive["counts"]
        keep = np.broadcast_to(archive["retained"],y.shape)
        for field,numerical in zip(fields,(-178.8441483836359,185.28085413625377,364.1250025198897)):
            np.testing.assert_array_equal(np.isfinite(field),keep)
            assert np.any(keep & (y == 0) & (field != 0))
            assert np.nansum(field) == pytest.approx(numerical, abs=1e-7)


def test_disjoint_native_events_and_exact_count_partition():
    from verify_release_profiles import source_counts_path

    data = json.loads((ROOT/"results/validation/epoch_events.json").read_text())
    assert data["epochs"]["early"]["weeks"] == [10,113]
    assert data["epochs"]["late"]["weeks"] == [114,271]
    assert data["duplicate_event_keys_across_epochs"] == 0
    assert data["duplicate_event_keys_in_some_epoch"] == 0
    arrays = [ROOT/f"results/{p}/response_bank.npz" for p in ("final/profiles/early","release/late")]
    arrays.append(source_counts_path(ROOT))
    with np.load(arrays[0]) as e, np.load(arrays[1]) as l, np.load(arrays[2]) as s:
        np.testing.assert_array_equal(e["counts"] + l["counts"],s["counts"])
        with np.load(ROOT/"results/validation/source_counts.npz") as compact:
            np.testing.assert_array_equal(s["counts"],compact["counts"])


def test_solid_angle_alignment_and_joint_population():
    from plot_validation_figures import weighted_car_rebin, wcda_mask_curve
    from types import SimpleNamespace

    field = np.array([[1.,2.,3.,4.],[4.,3.,2.,1.],[0.,4.,2.,5.],[0.,0.,4.,4.]])
    lat = np.linspace(-90,90,5)
    coarse = weighted_car_rebin(field,lat,2)
    full_flux = (field * np.diff(np.sin(np.deg2rad(lat)))[:,None]).sum()
    coarse_flux = (coarse * 2*np.diff(np.sin(np.deg2rad(lat[::2])))[:,None]).sum()
    assert full_flux == pytest.approx(coarse_flux)
    np.testing.assert_allclose(weighted_car_rebin(np.ones((4,4)),lat,2),1)
    x, q = wcda_mask_curve(SimpleNamespace(validation=ROOT/"results/validation"))
    assert len(x) > 0
    assert np.all(np.diff(q,axis=0) >= 0)
    record = json.loads((ROOT/"results/validation/population_consistency.json").read_text())
    class_median_sum = sum(np.array(v)[1] for v in record["wcda_inner_differential_intensity_quantiles"].values())
    assert np.max(abs(q[1] - class_median_sum)) > 1e-16


def test_new_angular_tier_preserves_matched_fit_and_frozen_gate():
    from lat_validate_refinement import verify

    validation = ROOT / "results/validation"
    recorded = json.loads((validation / "late_refinement.json").read_text())
    config = json.loads((ROOT / "configs/cycle4/production.json").read_text())
    actual = verify(ROOT / "results/release/late", validation / "refined_components.npz", config)
    assert actual["additional_bank_sha256"] == recorded["additional_bank_sha256"]
    assert len(actual["components"]) == 6
    for name, component in actual["components"].items():
        reference = recorded["components"][name]
        assert component["passes_two_percent"] == reference["passes_two_percent"]
        assert component["relative_l1"] == pytest.approx(reference["relative_l1"], abs=1e-12)
        np.testing.assert_allclose(component["relative_band_totals"], reference["relative_band_totals"], atol=1e-12, rtol=0)
    for domain, domain_result in actual["domains"].items():
        expected = recorded["domains"][domain]
        assert domain_result["photons"] == expected["photons"]
        for profile, row in domain_result["profiles"].items():
            contrast = row["contrast"]
            reference = expected["profiles"][profile]["contrast"]
            assert contrast["refined"] == pytest.approx(reference["refined"], rel=0, abs=2e-5)
            models = row["models"]
            difference = models["radial"]["direct_deviance"] - models["conventional"]["direct_deviance"]
            assert difference == pytest.approx(contrast["refined"], rel=0, abs=1e-7)
            drift = abs(difference - contrast["previous"])
            same_sign = np.sign(difference) == np.sign(contrast["previous"])
            assert contrast["passes"] == (same_sign and drift <= 25 and drift <= 0.10 * abs(difference))
            assert contrast["passes"] == reference["passes"]
            assert max(model["direct_kkt"] for model in models.values()) <= 2e-6
