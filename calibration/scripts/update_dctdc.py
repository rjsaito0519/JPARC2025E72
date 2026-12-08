import uproot

detector_id_list = {
    "BLC1": 101, # (1a: 101, 1b: 102)
    "BLC2": 103, # (1a: 103, 1b: 104)
}

# -- prepare HDPRM data  -----------------------------------
class DctdcData(dict):
    def __init__(self, values, kept_keys):
        super().__init__(values)
        self.kept_keys = tuple(kept_keys)


def make_dictdata(root_file_path, *, input_path=None):
    """Validate planes and retain only explicitly audited zero-hit halves."""
    import math
    from pathlib import Path
    import awkward as ak
    import numpy as np

    names = [name for name in detector_id_list if name in Path(root_file_path).name]
    if len(names) != 1:
        raise ValueError(f"DCTDC: cannot identify BLC1/BLC2 from {Path(root_file_path).name}")
    detector = names[0]
    detector_id = detector_id_list[detector]
    metadata = ("tdc_fit_valid", "tdc_fit_status", "tdc_fit_covariance", "tdc_fit_method")
    keep_name = "tdc_fit_keep_existing"
    audit_names = ("tdc_half_entries", "tdc_half_wire_bounds")
    input_token = None
    resolved_input = None
    try:
        with uproot.open(root_file_path) as root:
            if "dc_tdc_input_token" in root:
                input_token = str(root["dc_tdc_input_token"])
            if input_path is not None and input_token is not None:
                from common.lib import qa_session
                resolved_input = Path(input_path).resolve(strict=True)
                if input_token != qa_session.input_token(resolved_input):
                    raise ValueError("fit output belongs to a different decode input; refit required")
            tree = root["tree"]
            branches = set(tree.keys())
            if not {"ch", "tdc_p0_val"} <= branches:
                raise ValueError(f"{detector}: missing ch or tdc_p0_val branch")
            present = set(metadata) & branches
            if present and present != set(metadata):
                raise ValueError(f"{detector}: incomplete TDC fit metadata: missing {sorted(set(metadata) - present)}")
            has_keep = keep_name in branches
            if has_keep and (present != set(metadata) or not set(audit_names) <= branches):
                raise ValueError(f"{detector}: keep-existing requires complete fit and projection audit metadata")
            fields = ["ch", "tdc_p0_val"] + (list(metadata) if present else [])
            if has_keep:
                fields += [keep_name, *audit_names]
            rows = ak.to_list(tree.arrays(fields, library="ak"))
    except (OSError, KeyError, TypeError, ValueError) as error:
        raise ValueError(f"{detector} DCTDC candidate invalid: {error}") from error
    planes, retained = {}, {}
    half_names = ("a_lo", "a_hi", "b_lo", "b_hi")
    expected_bounds = [0, 15, 16, 31, 0, 15, 16, 31]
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
        if present:
            for name in metadata:
                if not isinstance(row[name], list) or len(row[name]) != 4:
                    raise ValueError(f"{detector} plane {channel}: {name} must have four half-channel values")
        keep = [0] * len(values)
        if has_keep:
            if (not isinstance(row[keep_name], list) or len(row[keep_name]) != 4
                    or any(type(value) is not int or value not in (0, 1) for value in row[keep_name])
                    or not isinstance(row[audit_names[0]], list) or len(row[audit_names[0]]) != 4
                    or any(isinstance(value, bool) or not isinstance(value, (int, float))
                           or not math.isfinite(value) or value < 0 for value in row[audit_names[0]])
                    or row[audit_names[1]] != expected_bounds
                    or any(type(value) is not int for value in row[audit_names[1]])):
                raise ValueError(f"{detector} plane {channel}: invalid keep-existing projection audit")
            keep = row[keep_name]
        for index, value in enumerate(values):
            label = half_names[index] if len(values) == 4 else ("a" if index == 0 else "b")
            if keep[index]:
                valid, status, covariance, method = (row[name][index] for name in metadata)
                if (row["tdc_half_entries"][index] != 0
                        or type(valid) is not int or valid != 0
                        or type(status) is not int or status != -1
                        or type(covariance) is not int or covariance != -1
                        or method != "dc_tdc_no_entries_keep_existing"
                        or not isinstance(value, (int, float)) or isinstance(value, bool)
                        or not math.isnan(value)):
                    raise ValueError(f"{detector} plane {channel} {label}: unverified keep-existing request")
                retained.setdefault(channel, []).append(index)
                continue
            if (isinstance(value, bool) or not isinstance(value, (int, float))
                    or not math.isfinite(value) or value <= 0):
                raise ValueError(f"{detector} plane {channel} {label}: non-finite/non-positive TDC t0 {value!r}")
            if present:
                valid, status, covariance, method = (row[name][index] for name in metadata)
                if (type(valid) is not int or valid != 1
                        or type(status) is not int or status not in (0, 4000)
                        or type(covariance) is not int or covariance not in (2, 3)
                        or not isinstance(method, str) or not method.strip()
                        or method.strip().lower() in ("none", "invalid", "failed", "unknown")
                        or (has_keep and row["tdc_half_entries"][index] <= 0)):
                    raise ValueError(f"{detector} plane {channel} {label}: invalid fit metadata "
                                     f"valid={valid!r}, status={status!r}, covariance={covariance!r}, method={method!r}")
        planes[channel] = values
    missing = sorted(set(range(8)) - set(planes))
    if missing:
        raise ValueError(f"{detector}: missing planes {missing}")
    if retained and input_path is not None:
        if input_token is None or resolved_input is None:
            raise ValueError(f"{detector}: keep-existing requires the original decode input token")
        particle = Path(root_file_path).stem.rsplit("_", 1)[-1]
        if particle not in ("K", "Pi"):
            raise ValueError(f"{detector}: particle unavailable for keep-existing verification")
        try:
            with uproot.open(resolved_input) as raw:
                for channel, halves in retained.items():
                    for half in halves:
                        side = "a" if half < 2 else "b"
                        name = f"{detector}{side}_CTDC_vs_HitPat_plane{channel}_{particle}"
                        histogram = raw[name]
                        counts = histogram.values(flow=False)
                        edges = histogram.axes[0].edges()
                        first_wire, last_wire = expected_bounds[2 * half:2 * half + 2]
                        first = int(np.searchsorted(edges, first_wire, side="right") - 1)
                        last = int(np.searchsorted(edges, last_wire, side="right") - 1)
                        if first < 0 or first > last or last >= counts.shape[0]:
                            raise ValueError(f"{name}: invalid physical wire axis")
                        selected = counts[first:last + 1]
                        if not np.isfinite(selected).all() or np.any(selected != 0):
                            raise ValueError(f"{name} {half_names[half]}: keep-existing requested for nonempty raw projection")
            from common.lib import qa_session
            if (Path(input_path).resolve(strict=True) != resolved_input
                    or qa_session.input_token(resolved_input) != input_token):
                raise ValueError("decode input changed during keep-existing verification")
        except (OSError, KeyError, TypeError, ValueError) as error:
            raise ValueError(f"{detector} keep-existing verification failed: {error}") from error
    kept_keys = []
    for channel, halves in retained.items():
        for half in halves:
            cid = detector_id + (half >= 2)
            first_wire = 0 if half % 2 == 0 else 16
            kept_keys.extend(f"{cid}-{channel}-{wire}" for wire in range(first_wire, first_wire + 16))
    kept_set = set(kept_keys)
    data = {}
    for channel, values in planes.items():
        for wire in range(32):
            if len(values) == 4:
                p0_a, p0_b = (values[0], values[2]) if wire < 16 else (values[1], values[3])
            else:
                p0_a, p0_b = values[0], values[1] if len(values) == 2 else values[0]
            for cid, value in ((detector_id, p0_a), (detector_id + 1, p0_b)):
                key = f"{cid}-{channel}-{wire}"
                if key not in kept_set:
                    data[key] = [value, -0.8333333333]
    return DctdcData(data, kept_keys) if kept_keys else data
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
