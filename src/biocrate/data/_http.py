"""Shared HTTP behavior. Import requests only for online operations."""

import re


def get(url, **params):
    import requests

    response = requests.get(url, params=params or None, timeout=30)
    response.raise_for_status()
    return response


def numeric_id(value, prefix):
    text = str(value).strip().upper().removeprefix(prefix + ":")
    if not re.fullmatch("[1-9][0-9]*", text):
        raise ValueError(f"Invalid {prefix} identifier: {value!r}")
    return text
