"""Small argument checks shared by the modules."""


def check_choice(name: str, value, choices):
    """Raise a ValueError naming the allowed values when `value` is not one of `choices` (R: match.arg())."""
    if value not in choices:
        raise ValueError(f"{name} must be one of {', '.join(repr(c) for c in choices)} (got {value!r})")
