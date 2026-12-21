# SPDX-License-Identifier: Apache-2.0
"""The parameter registry (parameters.toml): which keys a fit may move, where each lives, its range,
its prior, its kind and scope, and how it is transformed (protocol
§3.5, §4).

A key bounded to [a, b] is fitted as u = logit((g(value) - g(a)) / (g(b) - g(a))), with g the
identity for a "linear" key and log for a "log" key (a positive scale). The fit is unconstrained in
u and every value stays inside its range.

The prior is Gaussian in u. Its centre is the registry's `prior.centre`, else the key's default
(the base configuration's value). Its sd is `prior.sd` (in the value's units) or `prior.log_sd` (in
log value, for a log key), mapped into u at the centre; without either it is DEFAULT_PRIOR_SD_U,
which puts the central 95 % of the range inside +-2 sd for a centre in the middle of the range.

Each key has a state, the registry's recommendation:
  fit       in the default fitted set
  optional  fitted only when the calibration asks for it ([fit].add or keys); `reason` says why not by default
  fixed     left at the base value (`reason` says why); a calibration may still ask for it

and a kind (best-practice plan §4.2):
  trait        a measurable property, with a prior from evidence
  effective    a scheme property: its value belongs to this model structure (labelled as such)
  numerical    never calibrated
  observation  a term of a target's observation model (kappa), never written to an ED-MORE config

and a scope: "plant_type" (shared by every tower of that type), "site", or "observation".

A group of PFTs ([fit].groups) fits each per-PFT key once for all of them: a factor on their base
values (group). A log key scales them and a linear key shifts them, so their ratios or differences stay
the base files'; the prior is the PFTs' own priors combined.

A prior centre of "eeo" is the eco-evolutionary optimality value from the site's climate (priors.py),
for stomatal_g1 and vcmax25. `meta` holds a meta-analysis prior per plant type ([fit].plant_type):
the prior of a key without an EEO centre, reported beside the EEO one otherwise. `fixed_at =
"kattge_knorr"` fixes a shape key at Kattge & Knorr's value for the site's growth temperature, set in
every run. A key that acts through one process (the wet canopy, night, snow, drought) names it in
`process`: the fit fixes it when the kept data sample that process too rarely (data_rules.py).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field, replace

import numpy as np

from edmore.config import load_toml

DEFAULT_PRIOR_SD_U = math.log(0.975 / 0.025) / 2.0     # 1.832: logit(0.975) / 2
GRADIENT_STEP_U = 0.04                                   # the central-difference step in u (~1 % of the range)
TRANSFORMS = ("linear", "log")
FILES = ("pft", "main", "obs")     # "obs": an observation key (kappa), never written to a config
STATES = ("fit", "optional", "fixed")
PROCESSES = ("", "wet_canopy", "night", "snow", "drought")
KINDS = ("trait", "effective", "numerical", "observation")
SCOPES = ("plant_type", "site", "observation")
FIXED_AT = ("", "kattge_knorr")
EEO_KEYS = ("pft.stomatal_g1", "pft.vcmax25")
PRIOR_KEYS = ("centre", "sd", "log_sd", "source")
#: every field a registry entry may hold
ENTRY_KEYS = {"file", "key", "pft", "range", "transform", "state", "reason", "process", "shape", "kind",
              "scope", "fixed_at", "meta", "prior", "default", "source"}


@dataclass
class Param:
    name: str                  # the registry's name for the key
    file: str                  # "pft" (the PFT TOML), "main" or "obs"
    key: str                   # dotted TOML key, e.g. "pft.stomatal_g1" or "aerodynamics.soil_rough"
    lo: float
    hi: float
    transform: str = "linear"
    pft: int | None = None     # 1-based element of a per-PFT array (file = "pft")
    default: float | None = None
    source: str = ""
    state: str = "fit"
    reason: str = ""           # why a key is not in the default set
    process: str = ""          # the one process it acts through, if any (fixed without coverage)
    shape: bool = False        # a shape key of the leaf's light response: never fitted beside kappa
    kind: str = "trait"
    scope: str = "plant_type"
    fixed_at: str = ""         # "kattge_knorr": fixed at the growth temperature's value (priors.py)
    meta: dict = field(default_factory=dict)    # plant type -> a meta-analysis prior {centre, sd | log_sd, source}
    prior: dict = field(default_factory=dict)   # centre, sd or log_sd, source
    plant_type: str = ""       # the plant type of the key's PFT ([fit].plant_type, or its entry of plant_types)
    base: str = ""             # the registry's name of a per-PFT key fitted on several PFTs (name_of)
    members: tuple = ()        # a group's key (group): (PFT, its base value) for each PFT it sets; its value is
                               #   their factor (log key) or shift (linear key)

    # ----- the transform ------------------------------------------------------------------------
    def _g(self, x):
        return np.log(x) if self.transform == "log" else np.asarray(x, dtype=float)

    def position(self, value) -> float:
        """Where a value lies in the range, 0 at the lower bound and 1 at the upper (after g)."""
        ga, gb = self._g(self.lo), self._g(self.hi)
        return float((self._g(value) - ga) / (gb - ga))

    def to_u(self, value):
        p = (self._g(value) - self._g(self.lo)) / (self._g(self.hi) - self._g(self.lo))
        if np.any(p <= 0.0) or np.any(p >= 1.0):
            raise ValueError(f"{self.name}: {value} is not strictly inside [{self.lo}, {self.hi}]")
        return np.log(p / (1.0 - p))

    def to_value(self, u):
        ga, gb = self._g(self.lo), self._g(self.hi)
        p = 1.0 / (1.0 + np.exp(-np.asarray(u, dtype=float)))
        y = ga + p * (gb - ga)
        return np.exp(y) if self.transform == "log" else y

    def dg_du(self, u):
        """d g(value) / d u at u (g: log for a log key, the identity otherwise)."""
        p = 1.0 / (1.0 + np.exp(-np.asarray(u, dtype=float)))
        return p * (1.0 - p) * (self._g(self.hi) - self._g(self.lo))

    def dvalue_du(self, u):
        """d value / d u at u (the transform's slope, for covariances in the values' units)."""
        dg = self.dg_du(u)
        return dg * self.to_value(u) if self.transform == "log" else dg

    # ----- where a value goes -------------------------------------------------------------------
    def writes(self, value) -> list:
        """(PFT, value) for each element the key sets: its own PFT's (None for a key of no PFT), or each
        member's of a group, the group's factor times its base value (a log key) or its shift added (a
        linear key)."""
        if not self.members:
            return [(self.pft, float(value))]
        if self.transform == "log":
            return [(k, base * float(value)) for k, base in self.members]
        return [(k, base + float(value)) for k, base in self.members]

    # ----- the prior ----------------------------------------------------------------------------
    @property
    def centre(self) -> float:
        """The prior's centre: prior.centre, else the default. An "eeo" centre must have been
        resolved from the site's climate first (Calibration.keys)."""
        c = self.prior.get("centre")
        if c == "eeo":
            raise ValueError(f"{self.name}: its EEO prior centre is not resolved")
        return float(self.default if c is None else c)

    @property
    def u0(self) -> float:
        """The prior's centre in u (also where the fit starts)."""
        return float(self.to_u(self.centre))

    @property
    def sd_u(self) -> float:
        """The prior's sd in u: prior.sd (the value's units) or prior.log_sd (log value) mapped into
        u at the centre, else DEFAULT_PRIOR_SD_U."""
        u0 = self.u0
        if self.prior.get("sd") is not None:
            return float(self.prior["sd"]) / float(self.dvalue_du(u0))
        if self.prior.get("log_sd") is not None:
            return float(self.prior["log_sd"]) * self.centre / float(self.dvalue_du(u0))
        return DEFAULT_PRIOR_SD_U

    @property
    def sd_g(self) -> float:
        """The prior's sd in g (log value for a log key: its log_sd; the value's units otherwise: its sd)."""
        return self.sd_u * float(self.dg_du(self.u0))


def _check(p: Param):
    for what, value, allowed in (("file", p.file, FILES), ("transform", p.transform, TRANSFORMS),
                                 ("state", p.state, STATES), ("process", p.process, PROCESSES),
                                 ("kind", p.kind, KINDS), ("scope", p.scope, SCOPES),
                                 ("fixed_at", p.fixed_at, FIXED_AT)):
        if value not in allowed:
            raise ValueError(f"{p.name}: {what} must be one of {[a for a in allowed if a]}, not {value!r}")
    if (p.kind == "observation") != (p.file == "obs"):
        raise ValueError(f"{p.name}: an observation key, and only one, has file = \"obs\"")
    if p.prior.get("centre") == "eeo" and p.key not in EEO_KEYS:
        raise ValueError(f"{p.name}: an EEO centre exists only for {EEO_KEYS}")
    for t, m in p.meta.items():
        if not isinstance(m, dict) or set(m) - set(PRIOR_KEYS):
            raise ValueError(f"{p.name}: meta.{t} is a prior table {{ centre, sd | log_sd, source }}")
    if not p.lo < p.hi:
        raise ValueError(f"{p.name}: range must be increasing")
    if p.transform == "log" and p.lo <= 0.0:
        raise ValueError(f"{p.name}: a log transform needs a positive range")
    bad = set(p.prior) - set(PRIOR_KEYS)
    if bad:
        raise ValueError(f"{p.name}: unknown prior settings {sorted(bad)}; known: {PRIOR_KEYS}")
    if p.prior.get("sd") is not None and p.prior.get("log_sd") is not None:
        raise ValueError(f"{p.name}: give the prior's sd or its log_sd, not both")
    if p.prior.get("log_sd") is not None and p.transform != "log":
        raise ValueError(f"{p.name}: prior.log_sd needs a log transform")


def load(path) -> list[Param]:
    """Read the registry: one table per key. An unknown field is an error, so a misspelt one cannot
    be silently ignored."""
    out = []
    for name, e in load_toml(path).items():
        if not isinstance(e, dict):
            continue
        bad = set(e) - ENTRY_KEYS
        if bad:
            raise ValueError(f"{name}: unknown registry fields {sorted(bad)}; known: {sorted(ENTRY_KEYS)}")
        lo, hi = (float(x) for x in e["range"])
        p = Param(name=name, file=e["file"], key=e["key"], lo=lo, hi=hi, transform=e.get("transform", "linear"),
                  pft=e.get("pft", 1 if e["file"] == "pft" else None),
                  default=None if e.get("default") is None else float(e["default"]),
                  source=e.get("source", ""), state=e.get("state", "fit"), reason=e.get("reason", ""),
                  process=e.get("process", ""), shape=bool(e.get("shape", False)), kind=e.get("kind", "trait"),
                  scope=e.get("scope", "plant_type"), fixed_at=e.get("fixed_at", ""),
                  meta={k: dict(v) for k, v in e.get("meta", {}).items()}, prior=dict(e.get("prior", {})))
        _check(p)
        out.append(p)
    return out


def name_of(name: str, pft: int) -> str:
    """A per-PFT key's name on a PFT: the registry's on PFT 1, and `<name>_pft<k>` on PFT k."""
    return name if pft == 1 else f"{name}_pft{pft}"


def own_name(p: Param) -> str:
    """The name that means a per-PFT key on its own PFT alone, `<name>_pft<k>` on every PFT, PFT 1
    included (its key's name, the registry's, means every PFT's copy); any other key's name."""
    return f"{p.base}_pft{p.pft}" if p.file == "pft" else p.name


def fit_pfts(fit_settings: dict) -> list[tuple[int, str]]:
    """The PFTs whose per-PFT keys a fit moves, each with its plant type: [fit].pfts (default [1]) with
    [fit].plant_types, one per PFT (default [fit].plant_type for each)."""
    pfts = [int(k) for k in fit_settings.get("pfts", [1])]
    types = list(fit_settings.get("plant_types") or [fit_settings.get("plant_type", "")] * len(pfts))
    if not pfts or len(set(pfts)) != len(pfts) or min(pfts) < 1:
        raise ValueError(f"[fit].pfts = {pfts}: distinct PFT numbers from 1")
    if len(types) != len(pfts):
        raise ValueError(f"[fit].plant_types has {len(types)} entries; [fit].pfts has {len(pfts)}")
    return list(zip(pfts, types))


def candidates(registry: list[Param], fit_settings: dict) -> list[Param]:
    """Every key a fit could move: a per-PFT key (file "pft") once for each PFT of [fit].pfts, named by
    name_of and carrying that PFT's plant type; any other key once, with the first PFT's plant type."""
    pfts = fit_pfts(fit_settings)
    out = []
    for p in registry:
        if p.file != "pft":
            out.append(replace(p, plant_type=pfts[0][1], base=p.name))
            continue
        for k, ptype in pfts:
            out.append(replace(p, name=name_of(p.name, k), pft=k, plant_type=ptype, base=p.name,
                               meta=dict(p.meta), prior=dict(p.prior)))
    return out


def select(registry: list[Param], fit_settings: dict, priors: dict) -> list[Param]:
    """The keys a fit moves, from the registry and the calibration's [fit] and [priors] tables:

      [fit].keys        the exact list (any state, a fixed key included)
      [fit].add         keys added to the registry's default set (state "fit")
      [fit].remove      keys removed from it
      [fit].plant_type  the plant type whose meta-analysis prior a key without an EEO centre takes
      [fit].pfts        the PFTs whose per-PFT keys are fitted (default [1]), each key once per PFT,
                        `vcmax25` on PFT 1 and `vcmax25_pft2` on PFT 2 (name_of)
      [fit].plant_types each of those PFTs' plant type (default plant_type for each)
      [fit].groups      PFTs whose copies of a key are fitted as one (group, once the defaults are set)
      [priors.<key>]    a key's prior and range: centre, sd or log_sd, source, range

    A name in keys, add, remove or [priors] is a registry name (every PFT's copy) or a PFT's own
    (own_name: `vcmax25_pft1`, `vcmax25_pft2`); the PFT's own [priors] entry overrides the registry name's. An unknown name is an
    error, so a misspelling cannot silently drop a key."""
    cands = candidates(registry, fit_settings)
    names = {c.base for c in cands} | {own_name(c) for c in cands}
    for k in ("keys", "add", "remove"):
        unknown = [n for n in fit_settings.get(k, []) if n not in names]
        if unknown:
            raise ValueError(f"[fit].{k}: {unknown} are not in the registry")
    unknown = [n for n in priors if n not in names]
    if unknown:
        raise ValueError(f"[priors]: {unknown} are not in the registry")
    if "keys" in fit_settings and ("add" in fit_settings or "remove" in fit_settings):
        raise ValueError("[fit]: give `keys` (the exact list) or `add`/`remove`, not both")

    def named(c, listed):
        return c.base in listed or own_name(c) in listed
    if "keys" in fit_settings:
        chosen = [c for c in cands if named(c, fit_settings["keys"])]
    else:
        chosen = [c for c in cands if (c.state == "fit" or named(c, fit_settings.get("add", [])))
                  and not named(c, fit_settings.get("remove", []))]
    numerical = [c.name for c in chosen if c.kind == "numerical"]
    if numerical:
        raise ValueError(f"[fit]: {numerical} are numerical keys: never calibrated")
    out = []
    for p in chosen:
        if p.plant_type and p.plant_type in p.meta and p.prior.get("centre") != "eeo":
            p.prior = {**p.meta[p.plant_type]}
        over = {**priors.get(p.base, {}), **priors.get(own_name(p), {})}
        if "range" in over:
            p.lo, p.hi = (float(x) for x in over.pop("range"))
        p.prior = {**p.prior, **over}
        if "sd" in over:
            p.prior.pop("log_sd", None)
        if "log_sd" in over:
            p.prior.pop("sd", None)
        _check(p)
        out.append(p)
    #----- kappa takes up the level of the tower's GPP; a free shape key would trade with it
    if any(p.file == "obs" for p in out):
        shapes = [p.name for p in out if p.shape]
        if shapes:
            raise ValueError(f"[fit]: kappa (the GPP observation model's respiration error) is never fitted with "
                             f"a shape key of the leaf's light response: {shapes}")
    return out


def set_defaults(keys: list[Param], value_of) -> list[Param]:
    """Give every key its default: the registry's, else `value_of(key, file, pft)` (the base config's
    value, else the one the model's parameter record says it read). A key the model never read is an
    error: a misspelling, or a dead key. The prior's centre must lie strictly inside the range; the
    default need not (a base value at a bound is fine: the fit starts from the prior's centre)."""
    for p in keys:
        if p.default is None and p.file == "obs":
            p.default = float(p.prior.get("centre", 1.0))       # an observation key: no config holds it
        if p.default is None:
            v = value_of(p.key, p.file, p.pft)
            if v is None:
                raise KeyError(f"{p.name}: '{p.key}' is neither in the base {p.file} TOML nor in the "
                               "model's parameter record -- misspelt, or not read by this model")
            p.default = float(v)
        if not p.lo < p.centre < p.hi:
            raise ValueError(f"{p.name}: the prior's centre {p.centre} is not strictly inside [{p.lo}, {p.hi}]")
    return keys


def fit_groups(fit_settings: dict) -> list[list[int]]:
    """[fit].groups: lists of two or more of [fit].pfts, each PFT in one group at most."""
    pfts = [k for k, _ in fit_pfts(fit_settings)]
    groups = [[int(k) for k in g] for g in fit_settings.get("groups", [])]
    every = [k for g in groups for k in g]
    if any(len(g) < 2 for g in groups) or len(set(every)) != len(every) or set(every) - set(pfts):
        raise ValueError(f"[fit].groups = {groups}: lists of two or more of [fit].pfts {pfts}, "
                         "each PFT in one group at most")
    return groups


def group_name(name: str, pfts: list[int]) -> str:
    """A group's key: `<name>_pft1+3` for PFTs 1 and 3."""
    return f"{name}_pft" + "+".join(str(k) for k in pfts)


def group(keys: list[Param], fit_settings: dict) -> list[Param]:
    """The keys with each [fit].groups group's copies of a per-PFT key made one, in the place of its
    first PFT's copy. A group fits a key on all its PFTs or on none. Needs the defaults and the resolved
    priors (EEO centres, plant types) of the copies.

    The group's value is one factor on the PFTs' base values (their defaults): a log key scales them
    and a linear key shifts them, so their ratios or differences stay the base file's. Its range keeps
    every PFT's value inside its own range. Its prior is the PFTs' priors as one piece of evidence about
    the factor: in g (log for a log key, the identity otherwise) each says g(centre) - g(default) with
    its sd in g; the centre is their precision-weighted mean and the precision their mean. The PFTs'
    priors often share a source (the site's EEO optimum, one plant type's meta-analysis), so they are
    not counted as independent: identical priors give the group the same prior."""
    groups = fit_groups(fit_settings)
    if not groups:
        return keys
    out = list(keys)
    for pfts in groups:
        copies = {}
        for p in out:
            if p.file == "pft" and not p.members and p.pft in pfts:
                copies.setdefault(p.base, []).append(p)
        for base, ps in copies.items():
            if len(ps) != len(pfts):
                raise ValueError(f"[fit].groups: {base} is fitted on PFTs {sorted(p.pft for p in ps)} of the group "
                                 f"{pfts}: a group fits a key on all its PFTs or on none")
            ps.sort(key=lambda p: pfts.index(p.pft))
            first = next(i for i, p in enumerate(out) if p is ps[0])
            out[first] = _one_factor(base, ps)
            out = [p for p in out if not any(p is q for q in ps[1:])]
    return out


def _one_factor(base: str, ps: list[Param]) -> Param:
    """group's key for one group's copies of a key."""
    log = ps[0].transform == "log"
    if log and any(p.default <= 0.0 for p in ps):
        raise ValueError(f"[fit].groups: {base} has a base value <= 0 on PFTs {[p.pft for p in ps]}: a log key "
                         "scales positive values")
    g = math.log if log else float
    lo = max(g(p.lo) - g(p.default) for p in ps)
    hi = min(g(p.hi) - g(p.default) for p in ps)
    shift = [g(p.centre) - g(p.default) for p in ps]
    weight = [1.0 / p.sd_g ** 2 for p in ps]
    centre = sum(w * m for w, m in zip(weight, shift)) / sum(weight)
    sd = 1.0 / math.sqrt(sum(weight) / len(weight))
    source = "the PFTs' priors combined: " + "; ".join(f"PFT {p.pft}: {p.prior.get('source', p.source)}" for p in ps)
    if log:
        lo, hi, prior = math.exp(lo), math.exp(hi), {"centre": math.exp(centre), "log_sd": sd, "source": source}
    else:
        prior = {"centre": centre, "sd": sd, "source": source}
    if not lo < prior["centre"] < hi:
        raise ValueError(f"[fit].groups: {base} on PFTs {[p.pft for p in ps]}: no factor keeps every PFT inside "
                         f"its range around the combined prior centre ({lo:.4g} - {hi:.4g}, centre {prior['centre']:.4g})")
    p = replace(ps[0], name=group_name(base, [q.pft for q in ps]), pft=None, lo=lo, hi=hi,
                default=1.0 if log else 0.0, prior=prior, meta={},
                plant_type="+".join(q.plant_type for q in ps if q.plant_type),
                members=tuple((q.pft, float(q.default)) for q in ps))
    _check(p)
    return p


def interval(p: Param, u: float, sd_u: float, z: float) -> tuple[float, float]:
    """A +-z sd interval in u mapped to values: asymmetric, and inside the range."""
    a, b = float(p.to_value(u - z * sd_u)), float(p.to_value(u + z * sd_u))
    return (min(a, b), max(a, b))
