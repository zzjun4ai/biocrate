def one_hot_encode(value: str, alphabet: list[str] | dict[str, int]) -> list:
    if isinstance(alphabet, dict):
        if any(type(i) is not int for i in alphabet.values()) or set(alphabet.values()) != set(range(len(alphabet))):
            raise ValueError("Expected unique integer indices from 0 to len(alphabet) - 1")
    elif len(set(alphabet)) != len(alphabet):
        raise ValueError("Expected unique alphabet symbols")
    onehot = [0] * len(alphabet)
    if value not in alphabet:
        return onehot
    idx = alphabet.index(value) if isinstance(alphabet, list) else alphabet[value]
    onehot[idx] = 1
    return onehot
