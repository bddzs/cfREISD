def query_targets(fragment, target_index):
    """Compatibility query for older callers; V5 scoring builds its own index."""
    if hasattr(target_index, "query"):
        return target_index.query(fragment)
    return []

