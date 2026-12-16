"""Exact continuation settings for qualified stateless emcee red-blue moves."""

from math import isfinite

from emcee.moves import DEMove, DESnookerMove, Move, StretchMove

from .configured_initialization import MoveSchedule, _check_move_count


_OPTIONS = {StretchMove: ("a",), DEMove: ("sigma", "gamma0"), DESnookerMove: ("gammas",)}
_TYPES = {move.__name__: move for move in _OPTIONS}


def encode_moves(moves: MoveSchedule | None, nwalkers: int, ndim: int) -> list[dict]:
    """Record the exact move sequence, settings and positive relative weights.

    Parameters
    ----------
    moves : Move, sequence or None
        One of the qualified move classes, optionally weighted. None selects
        the default StretchMove.
    nwalkers, ndim : int
        Number of walkers and independent coordinates.

    Returns
    -------
    list of dict
        Version-independent named settings for reconstructing fresh moves.

    Raises
    ------
    ValueError
        If move state is unqualified or the ensemble complement is too small.
    """
    if moves is None:
        schedule = [StretchMove()]
    elif isinstance(moves, Move):
        schedule = [moves]
    else:
        schedule = list(moves)
    if not schedule:
        raise ValueError("Provide at least one emcee move.")
    result = []
    for entry in schedule:
        if isinstance(entry, Move):
            move, weight = entry, 1.0
        elif isinstance(entry, (tuple, list)) and len(entry) == 2:
            move, weight = entry
        else:
            raise ValueError("Each move entry needs a move and optional positive weight.")
        cls = type(move)
        if cls not in _OPTIONS:
            raise ValueError(f"{cls.__name__} has no qualified exact continuation settings.")
        allowed = {*_OPTIONS[cls], "nsplits", "randomize_split", "live_dangerously"}
        # DEMove recreates g0 from gamma0 and dimension on every proposal.
        transient = {"g0"} if cls is DEMove else set()
        if not allowed <= vars(move).keys() or vars(move).keys() - allowed - transient:
            raise ValueError(f"{cls.__name__} contains unqualified custom state.")
        if (isinstance(weight, bool) or not isinstance(weight, (int, float))
                or not isfinite(weight) or weight <= 0):
            raise ValueError("Move weights must be positive finite numbers.")
        splits = move.nsplits
        if type(splits) is not int or splits < 2:
            raise ValueError("Red-blue moves need an integer split count of at least two.")
        for option in ("randomize_split", "live_dangerously"):
            if type(getattr(move, option)) is not bool:
                raise ValueError(f"{option} must be Boolean.")
        if cls is DESnookerMove and splits != 4:
            raise ValueError("DESnookerMove requires four nonempty splits.")
        if cls is DEMove and nwalkers - ((nwalkers + splits - 1) // splits) < 2:
            raise ValueError("DEMove requires at least two walkers in every complementary ensemble.")
        for option in _OPTIONS[cls]:
            value = getattr(move, option)
            if value is None and option == "gamma0":
                continue
            if (isinstance(value, bool) or not isinstance(value, (int, float))
                    or not isfinite(value) or value < 0 or (option != "sigma" and value == 0)):
                raise ValueError(f"Invalid {cls.__name__} {option}.")
        result.append({"move": cls.__name__, "weight": float(weight),
                       "options": {name: getattr(move, name) for name in sorted(allowed)}})
    if not isfinite(sum(item["weight"] for item in result)):
        raise ValueError("The sum of move weights must be finite.")
    _check_move_count(nwalkers, ndim, [(entry if isinstance(entry, Move) else entry[0], 1)
                                      for entry in schedule])
    if nwalkers <= ndim:
        raise ValueError("Ensemble independence requires more walkers than free parameters.")
    return result


def decode_moves(records: list[dict], nwalkers: int, ndim: int) -> list[tuple[Move, float]]:
    """Construct qualified moves from recorded options and verify the round trip."""
    try:
        moves = [(_TYPES[item["move"]](**item["options"]), item["weight"]) for item in records]
        if encode_moves(moves, nwalkers, ndim) != records:
            raise ValueError("Saved move definitions did not round-trip.")
    except (AttributeError, KeyError, TypeError, ValueError) as exc:
        raise ValueError(f"Incompatible saved emcee move definitions: {exc}") from exc
    return moves
