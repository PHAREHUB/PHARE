def mhdGhostNbrFromReconstruction(reconstruction):
    if reconstruction is None or reconstruction == "":
        return None
    return {
        "constant": 2,
        "linear": 2,
        "weno3": 2,
        "wenoz": 4,
        "mp5": 4,
    }.get(str(reconstruction).lower())
