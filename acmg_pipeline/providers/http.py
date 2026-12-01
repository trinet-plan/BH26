"""Replayable, content-checked response cache with bounded HTTP retries."""

import gzip
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path
import threading
import time
from urllib.error import HTTPError, URLError
from urllib.parse import urlsplit
from urllib.request import Request, urlopen

from acmg_pipeline.atomic_write import write_text_atomically


class FetchError(ValueError):
    """Data unavailable; callers must not interpret this as a negative observation."""


def canonical_json(value, *, allow_nan=False):
    """Compact, key-sorted JSON for hashing. NaN/Infinity raise unless allow_nan is set."""
    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=False,
                      allow_nan=allow_nan)


class _HostGate:
    """When the last request to one host was sent, and the lock that orders the next ones."""

    def __init__(self):
        self.lock = threading.Lock()
        self.last_sent = float("-inf")


# Process-wide, so concurrent clients (provider steps in a thread pool, concurrent jobs) keep
# their spacing to a host between them rather than each keeping its own.
_host_gates: dict[str, _HostGate] = {}
_host_gates_lock = threading.Lock()


def _gate(host: str) -> _HostGate:
    with _host_gates_lock:
        gate = _host_gates.get(host)
        if gate is None:
            gate = _host_gates[host] = _HostGate()
        return gate


class CachedHttpClient:
    """Fetches through a content-checked replay cache; safe to share between threads.

    [Rate limiting]
      Requests to one host are started at least `delay` seconds apart (0.4 s by default,
      inside NCBI's three requests a second), counted across every client in the process.
      Requests to different hosts do not wait for each other, and a cache hit never waits.
      A retry also backs off, delay * 2**attempt, before taking its turn. (Every attempt used
      to sleep delay * 2**attempt first, the first one included, whatever the host - fine one
      request at a time, but no spacing at all between threads.)
    """

    def __init__(self, cache_dir, *, offline=False, timeout=20, attempts=3, delay=0.4,
                 opener=urlopen, sleeper=time.sleep):
        if not 1 <= attempts <= 5 or timeout <= 0 or delay < 0:
            raise ValueError("Invalid HTTP retry policy")
        self.cache_dir = Path(cache_dir)
        self.offline = offline
        self.timeout = timeout
        self.attempts = attempts
        self.delay = delay
        self.opener = opener
        self.sleeper = sleeper
        self.used = {}
        self._used_lock = threading.Lock()
        self.network_used = False

    def _record_use(self, key, entry):
        with self._used_lock:
            self.used[key] = entry

    def _wait_turn(self, url):
        """Block until a request to `url`'s host may be sent, then claim the slot."""
        gate = _gate(urlsplit(url).netloc)
        with gate.lock:
            wait = gate.last_sent + self.delay - time.monotonic()
            if wait > 0:
                self.sleeper(wait)
            gate.last_sent = time.monotonic()

    def fetch(self, url, *, data=None, response_format="json", dataset_version=None,
              allow_application_errors=False):
        # "text-gz" is the same contract as "text" for callers - the cached body is the
        # decompressed text, so a replay never has to decompress anything - but the fetch
        # itself must not decode the gzip stream as UTF-8 first. NCBI publishes the MANE
        # summary only as .gz.
        if not url.startswith("https://") or response_format not in {"json", "text", "text-gz"}:
            raise ValueError("HTTPS and JSON/text response formats are required")
        request_key = {"url": url, "data": data, "format": response_format,
                       "dataset_version": dataset_version}
        # Preserve existing cache identities for ordinary requests.
        if allow_application_errors:
            request_key["allow_application_errors"] = True
        key = hashlib.sha256(canonical_json(request_key).encode()).hexdigest()
        path = self.cache_dir / f"{key}.json"
        if path.exists():
            document = json.loads(path.read_text(encoding="utf-8"))
            body = document.get("body")
            digest = hashlib.sha256(canonical_json(body).encode()).hexdigest()
            if document.get("request") != request_key or digest != document.get("body_sha256"):
                raise FetchError("CACHE_INTEGRITY_FAILURE")
            self._record_use(key, {"path": str(path), "sha256": digest,
                                   "retrieved_at": document["retrieved_at"]})
            return document
        if self.offline:
            raise FetchError(f"OFFLINE_CACHE_MISS:{key}")
        payload = canonical_json(data).encode() if data is not None else None
        request = Request(url, data=payload, headers={"Accept": "application/json" if response_format == "json" else "text/plain",
                          "Content-Type": "application/json", "User-Agent": "BH26-ACMG/0.1"})
        for attempt in range(self.attempts):
            if attempt:
                self.sleeper(self.delay * (2 ** attempt))
            self._wait_turn(url)
            try:
                with self.opener(request, timeout=self.timeout) as response:
                    payload_bytes = response.read()
                if response_format == "text-gz":
                    payload_bytes = gzip.decompress(payload_bytes)
                raw = payload_bytes.decode("utf-8")
                self.network_used = True
                body = json.loads(raw) if response_format == "json" else raw
                if (not allow_application_errors and isinstance(body, dict)
                        and (body.get("errors") or body.get("error"))):
                    raise FetchError("REMOTE_APPLICATION_ERROR")
                break
            except HTTPError as exc:
                if exc.code not in {429, 500, 502, 503, 504} or attempt == self.attempts - 1:
                    raise FetchError(f"HTTP_ERROR:{exc.code}") from exc
            except (URLError, TimeoutError) as exc:
                if attempt == self.attempts - 1:
                    raise FetchError(f"NETWORK_UNAVAILABLE:{type(exc).__name__}") from exc
            except json.JSONDecodeError as exc:
                raise FetchError("INVALID_REMOTE_JSON") from exc
        document = {"request": request_key, "body": body,
                    "body_sha256": hashlib.sha256(canonical_json(body).encode()).hexdigest(),
                    "retrieved_at": datetime.now(timezone.utc).isoformat()}
        self.cache_dir.mkdir(parents=True, exist_ok=True)
        # Concurrent API jobs (and other processes on the same volume) share this directory,
        # so the entry is written aside and renamed: a reader never sees half a file.
        write_text_atomically(path, canonical_json(document) + "\n")
        self._record_use(key, {"path": str(path), "sha256": document["body_sha256"],
                               "retrieved_at": document["retrieved_at"]})
        return document
