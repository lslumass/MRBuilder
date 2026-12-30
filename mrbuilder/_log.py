"""Progress messages go through the standard logger 'mrbuilder'."""

import contextlib
import logging
import os
import sys

logger = logging.getLogger('mrbuilder')
logger.addHandler(logging.NullHandler())


def log(msg=''):
    logger.info(msg)


def warn(msg):
    logger.warning(msg)


@contextlib.contextmanager
def progress(verbose=True):
    """Print progress to stdout and warnings to stderr while active. Does
    nothing if verbose is False or the application configured the logger."""
    if not verbose or any(not isinstance(h, logging.NullHandler) for h in logger.handlers):
        yield
        return
    out, err = logging.StreamHandler(sys.stdout), logging.StreamHandler(sys.stderr)
    out.addFilter(lambda r: r.levelno < logging.WARNING)
    err.setLevel(logging.WARNING)
    level, propagate = logger.level, logger.propagate
    for h in (out, err):
        logger.addHandler(h)
    logger.setLevel(logging.INFO)
    logger.propagate = False
    try:
        yield
    finally:
        for h in (out, err):
            logger.removeHandler(h)
        logger.setLevel(level)
        logger.propagate = propagate


BLAS_VARS = ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS')


@contextlib.contextmanager
def one_blas_thread():
    """Worker processes started inside get one BLAS thread each (parallelism
    comes from the workers). Explicit settings win; the environment is restored."""
    added = [v for v in BLAS_VARS if v not in os.environ]
    os.environ.update({v: '1' for v in added})
    try:
        yield
    finally:
        for v in added:
            os.environ.pop(v, None)
