"""Provider evidence resolution under concurrency: the provider steps of one resolve() run in
threads, and the shared HTTP client keeps its spacing per host."""

import io
import threading
import time
import uuid

import pytest

from acmg_pipeline.providers.clingen_gene_validity import ClinGenGeneValidityProvider
from acmg_pipeline.providers.http import CachedHttpClient
from acmg_pipeline.services.resolve import ProviderEvidenceResolver


def _host() -> str:
    """A host no other test has used: the spacing is kept per host, process-wide."""
    return f"https://h{uuid.uuid4().hex[:12]}.example"


def _opener(log, *, fail_first=0):
    lock = threading.Lock()
    failures = {"left": fail_first}

    def opener(request, timeout):
        with lock:
            log.append((request.full_url, time.monotonic()))
            if failures["left"]:
                failures["left"] -= 1
                raise TimeoutError("test")
        return io.BytesIO(b'{"value": 1}')
    return opener


# -- CachedHttpClient ----------------------------------------------------------------------

def test_requests_to_one_host_are_spaced_out_across_threads(tmp_path):
    log, host = [], _host()
    client = CachedHttpClient(tmp_path, opener=_opener(log), delay=0.05)
    threads = [threading.Thread(target=client.fetch, args=(f"{host}/item/{i}",)) for i in range(4)]
    for thread in threads:
        thread.start()
    for thread in threads:
        thread.join()

    starts = sorted(at for _url, at in log)
    assert len(starts) == 4
    assert all(later - earlier >= 0.05 * 0.9 for earlier, later in zip(starts, starts[1:]))
    assert len(client.used) == 4


def test_the_first_request_to_a_host_and_other_hosts_do_not_wait(tmp_path):
    slept = []
    client = CachedHttpClient(tmp_path, opener=_opener([]), sleeper=slept.append, delay=5)
    client.fetch(f"{_host()}/a")
    client.fetch(f"{_host()}/b")
    assert slept == []


def test_a_cache_hit_never_waits(tmp_path):
    slept = []
    url = f"{_host()}/cached"
    CachedHttpClient(tmp_path, opener=_opener([])).fetch(url)
    client = CachedHttpClient(tmp_path, opener=None, sleeper=slept.append, delay=5)
    for _ in range(3):
        client.fetch(url)
    assert slept == []


def test_only_a_retry_backs_off(tmp_path):
    slept = []

    def sleeper(seconds):
        slept.append(seconds)
        time.sleep(seconds)

    log = []
    client = CachedHttpClient(tmp_path, opener=_opener(log, fail_first=2), sleeper=sleeper, delay=0.01)
    assert client.fetch(f"{_host()}/flaky")["body"] == {"value": 1}
    assert len(log) == 3
    # delay * 2**attempt before each retry; the backoff already covers the host spacing.
    assert slept == [0.02, 0.04]


def test_a_shared_snapshot_is_loaded_once():
    calls = []
    body = ('"FILE CREATED: 2026-11-01"\n"GENE SYMBOL","DISEASE ID (MONDO)","ONLINE REPORT"\n'
            '"MYH7","MONDO:0005045","https://example.org/r"\n')

    class Client:
        def fetch(self, url, **kwargs):
            calls.append(url)
            time.sleep(0.05)
            return {"body": body, "retrieved_at": "2026-11-01T00:00:00Z"}

    provider = ClinGenGeneValidityProvider(Client())
    answers = []
    threads = [threading.Thread(target=lambda: answers.append(provider.get_validity("MYH7")))
               for _ in range(4)]
    for thread in threads:
        thread.start()
    for thread in threads:
        thread.join()
    assert len(calls) == 1
    assert all(answer == answers[0] and answer[0]["source_version"] == "2026-11-01"
               for answer in answers)


# -- ProviderEvidenceResolver.resolve() -------------------------------------------------------

class _Resolver(ProviderEvidenceResolver):
    """Every step stubbed: each sleeps so the LAST step finishes FIRST, then writes one record,
    one failure and one manifest note under its own name."""

    STEPS = ["_add_synonymous_assessment", "_add_population", "_add_lof_mechanism",
             "_add_gene2phenotype_mechanism", "_add_cspec_mechanism",
             "_add_gene_disease_associations", "_add_gene_disease_draft", "_add_splice_default",
             "_add_initiation_assessment", "_add_pvs1_transcript_gates", "_add_region_assessment",
             "_add_variant_suite"]

    def __init__(self):
        super().__init__("unused-cache", offline=True)
        self.disease_matching_saw = None
        self.threads = set()

    def _annotate(self, identity, variant, resolved):
        return {"category": "annotation"}, []

    def _add_disease_matching(self, annotation, identity, resolved):
        self.disease_matching_saw = [r["step"] for r in resolved.records if "step" in r]
        resolved.records.append({"step": "_add_disease_matching"})
        resolved.note("shared", use_restriction="X", genes_queried=1, items=["_add_disease_matching"])


def _stub(name, position):
    def step(self, *args):
        self.threads.add(threading.get_ident())
        time.sleep(0.01 * (len(_Resolver.STEPS) - position))
        out = args[-1]
        out.records.append({"step": name})
        out.failures.append({"provider": name, "error": "e"})
        # Notes for one provider merge with each other; the merge must see them in step order.
        out.note("shared", use_restriction="X", genes_queried=1, items=[name])
    return step


for _position, _name in enumerate(_Resolver.STEPS):
    setattr(_Resolver, _name, _stub(_name, _position))


def test_steps_run_concurrently_and_merge_in_step_order(monkeypatch):
    monkeypatch.setenv("ACMG_PROVIDER_CONCURRENCY", "8")
    resolver = _Resolver()
    resolved = resolver.resolve({}, variant=None)

    order = _Resolver.STEPS[:6] + ["_add_disease_matching"] + _Resolver.STEPS[6:]
    assert [r.get("step") for r in resolved.records] == [None, *order]
    assert [f["provider"] for f in resolved.failures] == _Resolver.STEPS
    assert resolved.manifest == [{"provider": "shared", "evidence": 0, "use_restriction": "X",
                                  "errors": [], "genes_queried": 13, "items": order}]
    # Disease matching saw exactly the steps listed before it.
    assert resolver.disease_matching_saw == _Resolver.STEPS[:6]
    assert len(resolver.threads) > 1


def test_one_thread_gives_the_same_result(monkeypatch):
    monkeypatch.setenv("ACMG_PROVIDER_CONCURRENCY", "8")
    concurrent = _Resolver().resolve({}, variant=None)
    monkeypatch.setenv("ACMG_PROVIDER_CONCURRENCY", "1")
    sequential = _Resolver().resolve({}, variant=None)
    assert (concurrent.records, concurrent.failures, concurrent.manifest) == \
        (sequential.records, sequential.failures, sequential.manifest)


def test_a_step_that_raises_fails_resolve(monkeypatch):
    def broken(self, *args):
        raise RuntimeError("step broke")

    monkeypatch.setattr(_Resolver, "_add_splice_default", broken)
    with pytest.raises(RuntimeError, match="step broke"):
        _Resolver().resolve({}, variant=None)
