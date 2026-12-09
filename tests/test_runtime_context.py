from concurrent.futures import ThreadPoolExecutor
from threading import Barrier

from beamdesign import em, horn


def test_frequency_and_horn_configuration_are_isolated_between_threads():
    barrier = Barrier(2)

    def configure(freq, kind, physics):
        em.set_frequency(freq)
        horn.use(kind)
        horn.use_physics(physics)
        barrier.wait(timeout=10)
        return em.cfg.freq, horn._snapshot_context()

    with ThreadPoolExecutor(max_workers=2) as pool:
        results = list(pool.map(configure, (5.8e9, 10e9), ("conical", "dual_mode"), ("full", "legacy")))

    assert results[0][0] == 5.8e9
    assert results[0][1].kind == "conical"
    assert results[0][1].physics == "full"
    assert results[1][0] == 10e9
    assert results[1][1].kind == "dual_mode"
    assert results[1][1].physics == "legacy"


def test_scoped_frequency_and_horn_configuration_restore_on_exit():
    frequency = em._snapshot_context()
    configuration = horn._snapshot_context()

    with em.frequency_context(10e9), horn.configuration_context("dual_mode", physics="legacy"):
        assert em.cfg.freq == 10e9
        assert horn._snapshot_context().kind == "dual_mode"
        assert horn._snapshot_context().physics == "legacy"

    assert em._snapshot_context() == frequency
    assert horn._snapshot_context() == configuration
