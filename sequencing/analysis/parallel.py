"""Helpers for running the analysis steps on a dask.distributed cluster."""
import functools

from distributed import as_completed


def map_with_params(executor, func, items, *params):
    """executor.map over items, passing the same extra params to every call."""
    items = list(items)
    return executor.map(
        func, items, *[[p] * len(items) for p in params], pure=False)


def double_map(executor, func, future_lists, *params):
    """
    Map func over the elements of each of the lists the futures resolve to.
    Yields a list of futures per input future, an empty one if it failed.
    """
    for f in as_completed(future_lists):
        try:
            l = f.result()
        except Exception:
            yield []
        else:
            yield map_with_params(executor, func, l, *params)


def list_iterator(f):
    @functools.wraps(f)
    def inner(*args, **kwargs):
        return list(f(*args, **kwargs))
    return inner


def close_connection_and(f):
    @functools.wraps(f)
    def inner(*args, **kwargs):
        from django.db import connection
        connection.close()
        return f(*args, **kwargs)
    return inner
