def _end_requirement(fragment, mode):
    left = fragment.get("left_boundary_type") == "enzyme"
    right = fragment.get("right_boundary_type") == "enzyme"
    if mode in ("both_end", "both_enzyme"):
        return left and right
    if mode in ("one_end", "at_least_one_enzyme"):
        return left or right
    if mode == "exactly_one_enzyme":
        return left != right
    if mode in ("any", "all"):
        return True
    raise ValueError("Unknown fragment end requirement: " + str(mode))


def filter_fragments(fragments, protocol):
    selection = protocol.get("fragment_selection", {})
    end_rule = selection.get("end_requirement", {})
    mode = end_rule.get("mode", protocol.get("library", {}).get("fragment_end_rule", "both_end"))
    length = selection.get("length_filter", {})
    minimum = int(length.get("min_length", protocol.get("library", {}).get("size_selection", {}).get("min_bp", 100)))
    maximum = int(length.get("max_length", protocol.get("library", {}).get("size_selection", {}).get("max_bp", 250)))
    return [
        fragment
        for fragment in fragments
        if minimum <= int(fragment["length"]) <= maximum
        and _end_requirement(fragment, mode)
    ]

