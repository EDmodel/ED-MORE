# SPDX-License-Identifier: Apache-2.0
"""The regional run's split of the cells into regions: equal weights give the equal-cost split, unequal weights
(nodes of different speeds) split the cost in proportion, and the regions' order is the one whose slowest region is
fastest."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import run_regions  # noqa: E402


def grid(n=20):
    """A square of n x n cells, one per 0.1 degree, with a cost that rises to the north."""
    lat, lon = np.meshgrid(0.1 * np.arange(n), 0.1 * np.arange(n), indexing="ij")
    lat, lon = lat.ravel(), lon.ravel()
    return lat, lon, 1.0 + 3.0 * lat


def shares(cost, groups):
    return np.array([cost[g].sum() for g in groups]) / cost.sum()


def test_equal_weights_split_the_cost_equally_and_cover_every_cell_once():
    lat, lon, cost = grid()
    groups = run_regions.split(lat, lon, cost, np.arange(lat.size), [40, 40, 40, 40])
    assert sorted(np.concatenate(groups).tolist()) == list(range(lat.size))
    assert shares(cost, groups) == pytest.approx([0.25] * 4, abs=0.03)


def test_unequal_weights_split_the_cost_in_proportion():
    lat, lon, cost = grid()
    groups = run_regions.split(lat, lon, cost, np.arange(lat.size), [128, 40])
    assert shares(cost, groups) == pytest.approx([128 / 168, 40 / 168], abs=0.03)
    groups = run_regions.split(lat, lon, cost, np.arange(lat.size), [128, 40, 40, 128])
    assert shares(cost, groups) == pytest.approx(np.array([128, 40, 40, 128]) / 336, abs=0.04)


def test_equal_weights_do_not_depend_on_their_size():
    lat, lon, cost = grid()
    a = run_regions.split(lat, lon, cost, np.arange(lat.size), [1] * 5)
    b = run_regions.split(lat, lon, cost, np.arange(lat.size), [40] * 5)
    assert [g.tolist() for g in a] == [g.tolist() for g in b]


def split_by_count(lat, lon, cost, idx, k):
    """The split of k regions of equal cost as it is written without weights, to compare the default against."""
    if k == 1:
        return [idx]
    k1 = k // 2
    x = lat[idx] if np.ptp(lat[idx]) >= np.ptp(lon[idx]) else lon[idx]
    order = np.argsort(x, kind="stable")
    idx, xs = idx[order], x[order]
    running = np.cumsum(cost[idx])
    cuts = np.nonzero(np.diff(xs) > 1e-6)[0] + 1
    cut = int(cuts[np.argmin(abs(running[cuts - 1] - running[-1] * k1 / k))])
    return split_by_count(lat, lon, cost, idx[:cut], k1) + split_by_count(lat, lon, cost, idx[cut:], k - k1)


@pytest.mark.parametrize("k", [2, 3, 5, 6, 8])
def test_equal_weights_are_the_split_by_count(k):
    lat, lon, cost = grid()
    old = split_by_count(lat, lon, cost, np.arange(lat.size), k)
    new = run_regions.split(lat, lon, cost, np.arange(lat.size), [40] * k)
    assert [g.tolist() for g in new] == [g.tolist() for g in old]


def test_one_thread_count_serves_every_region_and_a_list_must_match():
    assert run_regions.region_threads([40], 3) == [40, 40, 40]
    assert run_regions.region_threads([128, 40], 2) == [128, 40]
    with pytest.raises(SystemExit, match="3 values for 2 regions"):
        run_regions.region_threads([128, 40, 40], 2)


def test_one_value_of_an_option_serves_every_region_and_a_list_must_match():
    assert run_regions.per_region(["sbatch"], 3, "--submit") == ["sbatch"] * 3
    assert run_regions.per_region(["a", "b"], 2, "--submit") == ["a", "b"]
    with pytest.raises(SystemExit, match="--submit gives 3 values for 2 regions"):
        run_regions.per_region(["a", "b", "c"], 2, "--submit")


def test_shares_set_the_cost_apart_from_the_threads():
    rng = np.random.default_rng(3)
    lat, lon = np.meshgrid(np.arange(20.0), np.arange(20.0))
    lat, lon = lat.ravel(), lon.ravel()
    cost = rng.uniform(1.0, 2.0, lat.size)
    by_share = run_regions.split(lat, lon, cost, np.arange(lat.size), [40.0, 40.0])
    by_threads = run_regions.split(lat, lon, cost, np.arange(lat.size), [40, 64])
    assert abs(cost[by_share[0]].sum() / cost.sum() - 0.5) < 0.03
    assert cost[by_threads[1]].sum() > cost[by_share[1]].sum()


def test_orders_count_each_placement_of_unequal_regions_once():
    assert list(run_regions.orders([40, 40, 40])) == [[0, 1, 2]]                   # equal regions: one order
    got = list(run_regions.orders([1.0, 1.0, 2.7, 1.0, 2.7]))
    assert len(got) == 10                                                       # 5! / (3! 2!) placements
    assert len({tuple([1.0, 1.0, 2.7, 1.0, 2.7][i] for i in o) for o in got}) == 10
    assert all(sorted(o) == list(range(5)) for o in got)


def test_the_balanced_split_is_never_slower_than_the_given_order():
    rng = np.random.default_rng(5)
    lat, lon = np.meshgrid(np.arange(30.0), np.arange(30.0))
    lat, lon = lat.ravel(), lon.ravel()
    cost = rng.uniform(1.0, 20.0, lat.size)
    weights = [1.0, 1.0, 1.0, 2.7, 2.7]
    slowest = lambda groups, w: max(cost[g].sum() / wi for g, wi in zip(groups, w))
    order, groups = run_regions.split_balanced(lat, lon, cost, weights)
    assert sorted(np.concatenate(groups).tolist()) == list(range(lat.size))
    assert slowest(groups, [weights[i] for i in order]) <= slowest(run_regions.split(lat, lon, cost, np.arange(lat.size), weights), weights)
    eq_order, eq_groups = run_regions.split_balanced(lat, lon, cost, [40] * 4)  # equal weights: the plain split
    assert eq_order == [0, 1, 2, 3]
    assert [g.tolist() for g in eq_groups] == [g.tolist() for g in run_regions.split(lat, lon, cost, np.arange(lat.size), [40] * 4)]


def test_a_wet_cell_costs_more_and_the_cost_saturates():
    c = run_regions.rain_cost([700.0, run_regions.RAIN_COST_HALF, 3000.0, 6000.0])
    assert c[0] < c[1] < c[2] < c[3] < 1.0
    assert abs(c[1] - 0.5) < 1e-12
    assert 5.0 < c[2] / c[0] < 20.0 and c[3] / c[2] < 1.3
