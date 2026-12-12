def one_hot_encode(value: str, alphabet: list[str] | dict[str, int]) -> list:
    onehot = [0] * len(alphabet)
    if value not in alphabet:
        return onehot
    idx = alphabet.index(value) if isinstance(alphabet, list) else alphabet[value]
    onehot[idx] = 1
    return onehot
