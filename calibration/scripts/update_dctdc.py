import uproot

detector_id_list = {
    "BLC1": 101, # (1a: 101, 1b: 102)
    "BLC2": 103, # (1a: 103, 1b: 104)
}

# -- prepare HDPRM data  -----------------------------------
def make_dictdata(root_file_path):
    """Validate all eight planes before returning any DCTDC replacement rows."""
    import math
    from pathlib import Path
    import awkward as ak

    names = [name for name in detector_id_list if name in Path(root_file_path).name]
    if len(names) != 1:
        raise ValueError(f"DCTDC: cannot identify BLC1/BLC2 from {Path(root_file_path).name}")
    detector = names[0]
    detector_id = detector_id_list[detector]
    metadata = ("tdc_fit_valid", "tdc_fit_status", "tdc_fit_covariance", "tdc_fit_method")
    try:
        with uproot.open(root_file_path) as root:
            tree = root["tree"]
            branches = set(tree.keys())
            if not {"ch", "tdc_p0_val"} <= branches:
                raise ValueError(f"{detector}: missing ch or tdc_p0_val branch")
            present = set(metadata) & branches
            if present and present != set(metadata):
                raise ValueError(f"{detector}: incomplete TDC fit metadata: missing {sorted(set(metadata) - present)}")
            fields = ["ch", "tdc_p0_val"] + (list(metadata) if present else [])
            rows = ak.to_list(tree.arrays(fields, library="ak"))
    except (OSError, KeyError, TypeError, ValueError) as error:
        raise ValueError(f"{detector} DCTDC candidate invalid: {error}") from error
    planes = {}
    half_names = ("a_lo", "a_hi", "b_lo", "b_hi")
    for row in rows:
        channel = row["ch"]
        if (isinstance(channel, bool) or not isinstance(channel, (int, float))
                or not math.isfinite(channel) or int(channel) != channel or channel not in range(8)):
            raise ValueError(f"{detector}: invalid plane {channel!r}; expected integer 0..7")
        channel = int(channel)
        if channel in planes:
            raise ValueError(f"{detector} plane {channel}: duplicate plane")
        values = row["tdc_p0_val"]
        if not isinstance(values, list) or len(values) not in (1, 2, 4):
            raise ValueError(f"{detector} plane {channel}: tdc_p0_val must have length 1, 2 or 4")
        if present and len(values) != 4:
            raise ValueError(f"{detector} plane {channel}: fit metadata requires four half-channel values")
        for index, value in enumerate(values):
            label = half_names[index] if len(values) == 4 else ("a" if index == 0 else "b")
            if (isinstance(value, bool) or not isinstance(value, (int, float))
                    or not math.isfinite(value) or value <= 0):
                raise ValueError(f"{detector} plane {channel} {label}: non-finite/non-positive TDC t0 {value!r}")
        if present:
            for name in metadata:
                if not isinstance(row[name], list) or len(row[name]) != 4:
                    raise ValueError(f"{detector} plane {channel}: {name} must have four half-channel values")
            for index, label in enumerate(half_names):
                valid, status, covariance, method = (row[name][index] for name in metadata)
                if (type(valid) is not int or valid != 1
                        or type(status) is not int or status not in (0, 4000)
                        or type(covariance) is not int or covariance not in (2, 3)
                        or not isinstance(method, str) or not method.strip()
                        or method.strip().lower() in ("none", "invalid", "failed", "unknown")):
                    raise ValueError(f"{detector} plane {channel} {label}: invalid fit metadata "
                                     f"valid={valid!r}, status={status!r}, covariance={covariance!r}, method={method!r}")
        planes[channel] = values
    missing = sorted(set(range(8)) - set(planes))
    if missing:
        raise ValueError(f"{detector}: missing planes {missing}")
    data = {}
    for channel, values in planes.items():
        for wire in range(32):
            if len(values) == 4:
                p0_a, p0_b = (values[0], values[2]) if wire < 16 else (values[1], values[3])
            else:
                p0_a, p0_b = values[0], values[1] if len(values) == 2 else values[0]
            data[f"{detector_id}-{channel}-{wire}"] = [p0_a, -0.8333333333]
            data[f"{detector_id + 1}-{channel}-{wire}"] = [p0_b, -0.8333333333]
    return data
# ---------------------------------------------------------------------------

# -- write HDPRM file  -----------------------------------
def update_file(target_file, data):
    buf = []
    n_update = 0
    with open(target_file) as f:
        for line in f:
            s_list = line.split()
            if s_list[0][0] == "#":
                buf.append(s_list)
                continue
            # key structure
            # Cid - Plid - WireId
            key_length = 3
            key = s_list[0]
            for i in range(1, key_length):
                key += "-"+s_list[i]
            if key in data.keys():
                for i in range(len(data[key])):
                    s_list[i+key_length] = data[key][i]
                n_update += 1               
            buf.append(s_list)

    with open(target_file, mode='w') as f:
        for l in buf:
            f.write('\t'.join(str(item) for item in l))
            f.write("\n")

    return len(data) == n_update
# ---------------------------------------------------------------------------
