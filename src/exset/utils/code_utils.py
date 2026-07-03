

def require(condition: bool, message: str) -> None:
    """
    Simply a clean wrapper for if ... raise ValueError(...) statements.
    """
    if not condition:
        raise ValueError(message)

