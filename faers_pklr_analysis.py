"""Indication and receipt-era stratified FAERS report and FDA label audit."""

import argparse
import csv
import hashlib
import json
import math
import re
import ssl
import statistics
import struct
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter
from datetime import datetime, timezone
from email.utils import parsedate_to_datetime
from io import BytesIO
from pathlib import Path

try:
    import certifi

    SSL_CTX = ssl.create_default_context(cafile=certifi.where())
except ImportError:
    SSL_CTX = ssl.create_default_context()

from scipy.stats import fisher_exact

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "faers"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

from itertools import combinations
from scipy.stats import false_discovery_control

API_EVENT = "https://api.fda.gov/drug/event.json"
API_LABEL = "https://api.fda.gov/drug/label.json"
UA = "PKLR-research/1.0"
_LAST_LIVE_TS = 0.0
LIVE_PACE_SECONDS = 1.65
PED_LT18_UPPER: dict[str, str] = {
    "800": "1.8",
    "801": "18",
    "802": "216",
    "803": "939.2142857142857",
    "804": "6574.5",
    "805": "157788",
}
PED_LT6_UPPER: dict[str, str] = {
    "800": "0.6",
    "801": "6",
    "802": "72",
    "803": "313.07142857142856",
    "804": "2191.5",
    "805": "52596",
}


def _build_ped_query(upper_map: dict[str, str]) -> str:
    clauses = [
        f"(patient.patientonsetage:[0 TO {hi}}} AND patient.patientonsetageunit:{unit})"
        for unit, hi in upper_map.items()
    ]
    return "(" + " OR ".join(clauses) + ")"


PED_LT18_Q = _build_ped_query(PED_LT18_UPPER)
PED_LT6_Q = _build_ped_query(PED_LT6_UPPER)


def _validate_openfda_payload(
    data: object, url: str, is_count_query: bool, source: str = "live"
) -> dict:
    """Validate OpenFDA JSON structure identically for both live and cached responses (12-branch hardened schema guard)."""
    if not isinstance(data, dict):
        raise RuntimeError(f"Malformed {source} OpenFDA JSON (expected object) for {url}")
    if "error" in data:
        err_obj = (
            data["error"]
            if isinstance(data["error"], dict)
            else {"code": "UNKNOWN", "message": str(data["error"])}
        )
        code = str(err_obj.get("code", ""))
        msg = str(err_obj.get("message", ""))
        raise RuntimeError(f"OpenFDA {source} API error payload ({code}): {msg} for {url}")
    results = data.get("results")
    if not isinstance(results, list):
        raise RuntimeError(f"Malformed {source} OpenFDA response (missing list 'results') for {url}")
    if "meta" in data and not isinstance(data.get("meta"), dict):
        raise RuntimeError(f"Malformed {source} OpenFDA response (non-dict 'meta') for {url}")
    if is_count_query:
        for row in results:
            term = row.get("term") if isinstance(row, dict) else None
            valid_term = (
                isinstance(term, (str, int, float))
                and not isinstance(term, bool)
                and str(term).strip() != ""
            )
            if (
                not isinstance(row, dict)
                or not valid_term
                or type(row.get("count")) is not int
                or row["count"] < 0
            ):
                raise RuntimeError(f"Malformed {source} OpenFDA count row in response for {url}")
    else:
        meta = data.get("meta")
        if not isinstance(meta, dict):
            raise RuntimeError(f"Malformed {source} OpenFDA response (missing dict 'meta') for {url}")
        meta_res = meta.get("results")
        if not isinstance(meta_res, dict):
            raise RuntimeError(
                f"Malformed {source} OpenFDA response (missing dict 'meta.results') for {url}"
            )
        total = meta_res.get("total")
        if type(total) is not int or total < 0:
            raise RuntimeError(
                f"Missing non-negative integer meta.results.total in {source} OpenFDA response for {url}"
            )
    return data


def write_cache(path, payload):
    with tempfile.NamedTemporaryFile(
        mode="w", dir=path.parent, prefix=path.name, suffix=".tmp", delete=False
    ) as handle:
        tmp = Path(handle.name)
        try:
            json.dump(payload, handle)
        except BaseException:
            tmp.unlink(missing_ok=True)
            raise
    tmp.replace(path)


def fetch_json(
    url: str,
    retries: int = 10,
    use_cache: bool = True,
    opener=None,
    sleep_base: float = 2.0,
    cache_dir: Path | None = None,
    pace_seconds: float | None = None,
) -> dict:
    """Strict OpenFDA JSON fetcher with polite pacing (1.65s) and Retry-After exponential backoff on HTTP 429/5xx.

    - Validates cached AND live JSON payloads with identical schema checks (_validate_openfda_payload).
    - Returns zero-match structure ONLY when HTTP status is strictly 404 AND error.code == 'NOT_FOUND'
      with 'no matches found' in error.message (NEVER on HTTP 200, 400, or 500).
    - Raises RuntimeError immediately on HTTP 200 error payloads, ENDPOINT_NOT_FOUND, non-404 NOT_FOUND,
      unexpected 404 NOT_FOUND, non-JSON/other 4xx, malformed cached JSON, missing meta.results.total,
      or exhausted retries.
    """
    global _LAST_LIVE_TS
    is_count_query = "count=" in urllib.parse.urlparse(url).query
    active_cache_dir = cache_dir if cache_dir is not None else CACHE_DIR
    cache_path = None
    if use_cache and (opener is None or cache_dir is not None):
        key = hashlib.sha256(url.encode("utf-8")).hexdigest()[:24]
        cache_path = active_cache_dir / f"{key}.json"
        if cache_path.exists():
            try:
                cached = json.loads(cache_path.read_text(encoding="utf-8"))
            except json.JSONDecodeError as exc:
                raise RuntimeError(f"Corrupt cached JSON at {cache_path} for {url}") from exc
            return _validate_openfda_payload(cached, url, is_count_query, source="cached")

    def default_open(req, timeout=30):
        return urllib.request.urlopen(req, timeout=timeout, context=SSL_CTX)

    open_fn = opener if opener is not None else default_open
    eff_pace = (
        (0.0 if opener is not None else LIVE_PACE_SECONDS) if pace_seconds is None else pace_seconds
    )
    last_err = None

    for attempt in range(retries):
        if eff_pace > 0.0:
            now = time.monotonic()
            wait_s = eff_pace - (now - _LAST_LIVE_TS)
            if wait_s > 0:
                time.sleep(wait_s)
            _LAST_LIVE_TS = time.monotonic()

        req = urllib.request.Request(url, headers={"User-Agent": UA})
        try:
            with open_fn(req, timeout=35) as resp:
                raw = resp.read().decode("utf-8", errors="replace")
            try:
                data = json.loads(raw)
            except json.JSONDecodeError as exc:
                raise RuntimeError(f"Non-JSON HTTP 200 OpenFDA response for {url}") from exc
            validated = _validate_openfda_payload(data, url, is_count_query, source="live")
            if cache_path is not None:
                write_cache(cache_path, validated)
            return validated

        except urllib.error.HTTPError as exc:
            body = ""
            try:
                body = exc.read().decode("utf-8", errors="replace")
            except Exception:
                body = ""
            parsed_err = None
            try:
                parsed_obj = json.loads(body) if body else None
                if isinstance(parsed_obj, dict) and isinstance(parsed_obj.get("error"), dict):
                    parsed_err = parsed_obj["error"]
            except json.JSONDecodeError:
                parsed_err = None

            if parsed_err:
                code = str(parsed_err.get("code", ""))
                msg = str(parsed_err.get("message", ""))
                if exc.code == 404 and code == "NOT_FOUND" and "no matches found" in msg.lower():
                    zero = {"meta": {"results": {"total": 0}}, "results": []}
                    if cache_path is not None:
                        write_cache(cache_path, zero)
                    return zero
                if code == "NOT_FOUND" and exc.code != 404:
                    raise RuntimeError(
                        f"OpenFDA anomalous HTTP {exc.code} with NOT_FOUND payload ({msg}) for {url}"
                    )
                if code == "ENDPOINT_NOT_FOUND" or exc.code in (400, 403, 404):
                    raise RuntimeError(f"OpenFDA fatal HTTP {exc.code} ({code}): {msg} for {url}")

            if exc.code in (429, 500, 502, 503, 504):
                last_err = RuntimeError(f"OpenFDA transient HTTP {exc.code}: {body[:200]}")
                ra = None
                if exc.headers:
                    ra_hdr = exc.headers.get("Retry-After")
                    if ra_hdr and str(ra_hdr).strip().isdigit():
                        ra = float(ra_hdr)
                    elif ra_hdr:
                        try:
                            ra = max(
                                0.0,
                                (
                                    parsedate_to_datetime(ra_hdr) - datetime.now(timezone.utc)
                                ).total_seconds(),
                            )
                        except (ValueError, TypeError, OverflowError):
                            pass
                backoff = min(65.0, sleep_base * (2 ** min(attempt, 5)))
                if ra is not None:
                    backoff = max(backoff, ra)
                time.sleep(backoff)
                continue
            raise RuntimeError(f"OpenFDA non-retryable HTTP {exc.code}: {body[:200]} for {url}") from exc

        except RuntimeError:
            raise
        except Exception as exc:
            last_err = exc
            time.sleep(min(30.0, sleep_base * (attempt + 1)))

    raise RuntimeError(f"OpenFDA fetch exhausted {retries} retries for {url}: {last_err}")


def run_self_test() -> None:
    """Verify all 12 fetch_json error-handling, HTTP status, meta:null, count-row, 429 Retry-After, and cache-schema branches."""

    class _FakeResp:
        def __init__(self, payload: bytes):
            self._b = payload

        def read(self):
            return self._b

        def __enter__(self):
            return self

        def __exit__(self, *args):
            return False

    def make_http_err(code: int, body: str, headers: dict | None = None):
        return urllib.error.HTTPError(
            "https://api.fda.gov/drug/event.json",
            code,
            "ERR",
            headers or {},
            BytesIO(body.encode("utf-8")),
        )

    nf_body = '{"error":{"code":"NOT_FOUND","message":"No matches found!"}}'

    # 1. Legitimate HTTP 404 NOT_FOUND with "no matches found" -> zero-count dict
    res0 = fetch_json(
        "https://api.fda.gov/drug/event.json?search=test&limit=1",
        use_cache=False,
        opener=lambda req, timeout=30: (_ for _ in ()).throw(make_http_err(404, nf_body)),
    )
    assert res0["meta"]["results"]["total"] == 0 and res0["results"] == []

    # 2. HTTP 200 containing NOT_FOUND error payload -> MUST raise RuntimeError
    try:
        fetch_json(
            "https://api.fda.gov/drug/event.json?search=test&limit=1",
            use_cache=False,
            opener=lambda req, timeout=30: _FakeResp(nf_body.encode("utf-8")),
        )
        raise AssertionError("Should reject HTTP 200 NOT_FOUND")
    except RuntimeError:
        pass

    # 3. HTTP 400 with NOT_FOUND -> MUST raise RuntimeError
    try:
        fetch_json(
            "https://api.fda.gov/drug/event.json?search=test&limit=1",
            use_cache=False,
            opener=lambda req, timeout=30: (_ for _ in ()).throw(make_http_err(400, nf_body)),
        )
        raise AssertionError("Should reject HTTP 400 NOT_FOUND")
    except RuntimeError:
        pass

    # 4. HTTP 500 with NOT_FOUND -> MUST raise RuntimeError
    try:
        fetch_json(
            "https://api.fda.gov/drug/event.json?search=test&limit=1",
            use_cache=False,
            opener=lambda req, timeout=30: (_ for _ in ()).throw(make_http_err(500, nf_body)),
        )
        raise AssertionError("Should reject HTTP 500 NOT_FOUND")
    except RuntimeError:
        pass

    # 5. HTTP 404 ENDPOINT_NOT_FOUND -> MUST raise RuntimeError
    try:
        fetch_json(
            "https://api.fda.gov/drug/bad.json?limit=1",
            use_cache=False,
            opener=lambda req, timeout=30: (_ for _ in ()).throw(
                make_http_err(404, '{"error":{"code":"ENDPOINT_NOT_FOUND","message":"No endpoint"}}')
            ),
        )
        raise AssertionError("Should reject ENDPOINT_NOT_FOUND")
    except RuntimeError:
        pass

    # 6. HTTP 404 NOT_FOUND with unexpected message -> MUST raise RuntimeError
    try:
        fetch_json(
            "https://api.fda.gov/drug/event.json?search=test&limit=1",
            use_cache=False,
            opener=lambda req, timeout=30: (_ for _ in ()).throw(
                make_http_err(404, '{"error":{"code":"NOT_FOUND","message":"Route missing"}}')
            ),
        )
        raise AssertionError("Should reject non-empty-match 404")
    except RuntimeError:
        pass

    # 7. HTTP 200 missing meta.results.total -> RuntimeError
    try:
        fetch_json(
            "https://api.fda.gov/drug/event.json?search=test&limit=1",
            use_cache=False,
            opener=lambda req, timeout=30: _FakeResp(b'{"meta":{},"results":[]}'),
        )
        raise AssertionError("Should reject missing meta.results.total")
    except RuntimeError:
        pass

    # 8. HTTP 503 exhausted retries -> RuntimeError after exact retry count
    calls = {"n": 0}

    def opener_503(req, timeout=30):
        calls["n"] += 1
        raise make_http_err(503, '{"error":{"code":"SERVER_ERROR","message":"busy"}}')

    try:
        fetch_json(
            "https://api.fda.gov/drug/event.json?search=test&limit=1",
            retries=2,
            use_cache=False,
            opener=opener_503,
            sleep_base=0.005,
        )
        raise AssertionError("Should fail on exhausted 503 retries")
    except RuntimeError:
        assert calls["n"] == 2

    # 9. Valid HTTP 200 count= query without meta.results.total -> OK
    res_c = fetch_json(
        "https://api.fda.gov/drug/event.json?search=test&count=patient.reaction.reactionmeddrapt.exact",
        use_cache=False,
        opener=lambda req, timeout=30: _FakeResp(b'{"results":[{"term":"ANXIETY","count":7}]}'),
    )
    assert res_c["results"][0]["count"] == 7

    # 10. Malformed cached JSON (missing total, meta:null, error payload, bool total) -> RuntimeError
    with tempfile.TemporaryDirectory() as tmpd:
        tmp_path = Path(tmpd)
        test_url = "https://api.fda.gov/drug/event.json?search=cachetest&limit=1"
        cache_file = tmp_path / f"{hashlib.sha256(test_url.encode('utf-8')).hexdigest()[:24]}.json"
        for bad_payload in [
            '{"results": []}',
            '{"meta": null, "results": []}',
            '{"meta": {"results": null}, "results": []}',
            nf_body,
            '{"meta": {"results": {"total": true}}, "results": []}',
        ]:
            cache_file.write_text(bad_payload, encoding="utf-8")
            try:
                fetch_json(test_url, use_cache=True, cache_dir=tmp_path)
                raise AssertionError(f"Should reject malformed cached JSON: {bad_payload}")
            except RuntimeError:
                pass

    # 11. Malformed count= rows (bad count, term:null, term:{}, meta:null) -> RuntimeError
    for bad_count_payload in [
        {"results": [{"term": "ANXIETY", "count": "bad"}]},
        {"results": [{"term": None, "count": 5}]},
        {"results": [{"term": {}, "count": 5}]},
        {"meta": None, "results": [{"term": "ANXIETY", "count": 5}]},
    ]:
        try:
            fetch_json(
                "https://api.fda.gov/drug/event.json?search=test&count=patient.reaction.reactionmeddrapt.exact",
                use_cache=False,
                opener=lambda req, timeout=30, p=bad_count_payload: _FakeResp(
                    json.dumps(p).encode("utf-8")
                ),
            )
            raise AssertionError(f"Should reject malformed count= response: {bad_count_payload}")
        except RuntimeError:
            pass

    # 12. HTTP 429 transient backoff recovery -> succeeds on 2nd attempt
    calls_429 = {"n": 0}

    def opener_429_recover(req, timeout=30):
        calls_429["n"] += 1
        if calls_429["n"] == 1:
            raise make_http_err(
                429,
                '{"error":{"code":"OVER_RATE_LIMIT","message":"rate limit"}}',
                headers={"Retry-After": "0"},
            )
        return _FakeResp(b'{"meta":{"results":{"total":42}},"results":[]}')

    res_429 = fetch_json(
        "https://api.fda.gov/drug/event.json?search=test429&limit=1",
        retries=3,
        use_cache=False,
        opener=opener_429_recover,
        sleep_base=0.005,
    )
    assert res_429["meta"]["results"]["total"] == 42 and calls_429["n"] == 2

    print(
        "SELF-TEST PASSED: all 12 fetch_json HTTP/404/200/400/500/503/429, meta:null, count-term/row, and cache-schema branches verified."
    )


def or_and_ci(a: int, b: int, c: int, d: int) -> tuple[float, float, float, float, float]:
    """Two-sided exact Fisher p-value, Woolf/Haldane-Anscombe OR & 95% CI, and proportion ratio (PR)."""
    _, pval = fisher_exact([[a, b], [c, d]], alternative="two-sided")
    n1 = a + b
    n2 = c + d
    p1 = a / n1 if n1 > 0 else 0.0
    p2 = c / n2 if n2 > 0 else 0.0
    pr = (p1 / p2) if p2 > 0 else (float("inf") if p1 > 0 else 1.0)
    if min(a, b, c, d) == 0:
        aa, bb, cc, dd = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    else:
        aa, bb, cc, dd = float(a), float(b), float(c), float(d)
    odds_ratio = (aa * dd) / (bb * cc)
    se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    ci_lo = math.exp(math.log(odds_ratio) - 1.96 * se)
    ci_hi = math.exp(math.log(odds_ratio) + 1.96 * se)
    return odds_ratio, ci_lo, ci_hi, float(pval), pr


def parse_faers_date(val: str | None) -> datetime | None:
    if not val:
        return None
    s = str(val).strip()
    if len(s) == 8 and s.isdigit():
        try:
            return datetime.strptime(s, "%Y%m%d")
        except ValueError:
            return None
    return None


def _to_es_float32(raw: object) -> float | None:
    """Match OpenFDA/Elasticsearch `patient.patientonsetage` IEEE-754 float32 field indexing."""
    try:
        v = float(str(raw).strip())
    except (TypeError, ValueError):
        return None
    if not math.isfinite(v):
        return None
    try:
        f32 = struct.unpack("<f", struct.pack("<f", v))[0]
    except OverflowError:
        return None
    return f32 if math.isfinite(f32) else None


def _is_pediatric_report(rec: dict, upper_map: dict[str, str] = PED_LT18_UPPER) -> bool:
    """Bit-for-bit OpenFDA/Elasticsearch float32 match for PED_LT18_Q / PED_LT6_Q (`[0 TO upper}`)."""
    patient = rec.get("patient", {})
    raw = patient.get("patientonsetage")
    unit = str(patient.get("patientonsetageunit") or "").strip()
    if raw is None or unit not in upper_map:
        return False
    val32 = _to_es_float32(raw)
    hi32 = _to_es_float32(upper_map[unit])
    if val32 is None or hi32 is None:
        return False
    return 0.0 <= val32 < hi32


END = "20261207"
BRANDS = {
    "mitapivat": ["PYRUKYND", "AQVESME"],
    "voxelotor": ["OXBRYTA"],
    "crizanlizumab": ["ADAKVEO"],
    "luspatercept": ["REBLOZYL"],
    "hydroxyurea": ["HYDREA", "DROXIA", "SIKLOS", "XROMI", "HYDROXYCARBAMIDE"],
    "L-glutamine": ["ENDARI"],
}
SCD = ["sickle cell", "sickle-cell", "drepanocytosis", "haemoglobin sc disease"]
THAL = ["thalassaemia", "thalassemia", "cooley"]
MDS = ["myelodysplastic", "myelodysplasia"]
IND = "patient.drug.drugindication"
DRUG = "patient.drug."


def token_query(field, values):
    return "(" + " OR ".join(f'{field}:"{v}"' for v in values) + ")"


def drug_queries(drug):
    names = BRANDS[drug]
    generics = [drug] + (["hydroxycarbamide"] if drug == "hydroxyurea" else [])
    generic = token_query(DRUG + "openfda.generic_name", generics)
    if drug == "L-glutamine":
        generic = "(" + generic + ' OR patient.drug.openfda.generic_name.exact:"GLUTAMINE")'
    union = (
        "("
        + " OR ".join(
            [
                generic,
                token_query(DRUG + "medicinalproduct", generics + names),
                token_query(DRUG + "openfda.brand_name", names),
            ]
        )
        + ")"
    )
    if drug == "L-glutamine":
        union = "(" + union + ' OR patient.drug.medicinalproduct.exact:"GLUTAMINE")'
    if drug == "hydroxyurea":
        indication = token_query(IND, SCD + THAL)
        generic, union = [f"({q} AND {indication})" for q in (generic, union)]
    return generic, union


def request_event(search, **params):
    query = urllib.parse.urlencode(dict(search=search, **params))
    return fetch_json(API_EVENT + "?" + query)


def acquire():
    # Stable sort on the unique report ID, with annual partitions if skip would exceed the API limit.
    all_reports, arms, counts = {}, {}, {}
    for drug in BRANDS:
        generic, union = drug_queries(drug)

        def dated(q, start="19000101", end=END):
            return f"({q}) AND receivedate:[{start} TO {end}]"

        counts[drug] = request_event(dated(generic), limit=1)["meta"]["results"]["total"]
        query = dated(union)
        total = request_event(query, limit=1)["meta"]["results"]["total"]
        periods = (
            [query]
            if total <= 25000
            else [dated(union, f"{y}0101", min(f"{y}1231", END)) for y in range(2004, 2027)]
        )
        ids = set()
        for q in periods:
            num = total if len(periods) == 1 else request_event(q, limit=1)["meta"]["results"]["total"]
            for skip in range(0, num, 300):
                page = request_event(
                    q, sort="safetyreportid.exact:asc", limit=min(300, num - skip), skip=skip
                )
                for r in page["results"]:
                    rid = r["safetyreportid"]
                    ids.add(rid)
                    if rid not in all_reports or int(r.get("safetyreportversion", 0)) > int(
                        all_reports[rid].get("safetyreportversion", 0)
                    ):
                        compact = {
                            k: r.get(k)
                            for k in (
                                "safetyreportversion",
                                "serious",
                                "seriousnessdeath",
                                "receivedate",
                                "companynumb",
                                "occurcountry",
                                "reporttype",
                            )
                        }
                        compact["qualification"] = (r.get("primarysource") or {}).get("qualification")
                        p = r["patient"]
                        compact["patient"] = {
                            k: p.get(k) for k in ("patientonsetage", "patientonsetageunit", "patientsex")
                        }
                        compact["pts"] = {x["reactionmeddrapt"].upper() for x in p["reaction"]}
                        compact["drug"] = [
                            (
                                (d.get("medicinalproduct") or "").upper(),
                                tuple(
                                    x.upper() for x in (d.get("openfda") or {}).get("generic_name", [])
                                ),
                                tuple(x.upper() for x in (d.get("openfda") or {}).get("brand_name", [])),
                                (d.get("drugindication") or "").lower(),
                                d.get("actiondrug"),
                                d.get("drugcharacterization"),
                                d.get("drugstartdate"),
                                d.get("drugenddate"),
                            )
                            for d in p["drug"]
                        ]
                        all_reports[rid] = compact
        assert len(ids) == total, (drug, len(ids), total)
        print(drug, total, flush=True)
        arms[drug] = ids
    return all_reports, arms, counts


ENDPOINTS = {
    "PT_ALT_INCREASED": ["ALANINE AMINOTRANSFERASE INCREASED"],
    "PT_AST_INCREASED": ["ASPARTATE AMINOTRANSFERASE INCREASED"],
    "PT_DILI": ["DRUG-INDUCED LIVER INJURY"],
    "COMP_HEPATOTOX": [
        "ALANINE AMINOTRANSFERASE INCREASED",
        "ASPARTATE AMINOTRANSFERASE INCREASED",
        "DRUG-INDUCED LIVER INJURY",
        "HEPATOCELLULAR INJURY",
        "HEPATIC FAILURE",
        "LIVER INJURY",
    ],
    "COMP_ENDOCRINE_BONE": [
        "OESTRADIOL DECREASED",
        "OESTROGEN DECREASED",
        "BONE DENSITY DECREASED",
        "OSTEOPENIA",
        "OSTEOPOROSIS",
        "TESTOSTERONE INCREASED",
    ],
    "COMP_ACUTE_HEMOLYSIS": [
        "HAEMOLYSIS",
        "HAEMOLYTIC ANAEMIA",
        "HAEMOLYTIC CRISIS",
        "INTRAVASCULAR HAEMOLYSIS",
    ],
    "PT_INSOMNIA": ["INSOMNIA"],
    "PT_NAUSEA": ["NAUSEA"],
    "PT_SICKLE_CELL_CRISIS": ["SICKLE CELL ANAEMIA WITH CRISIS"],
    "COMP_VOC_ACUTE_CHEST": ["SICKLE CELL ANAEMIA WITH CRISIS", "ACUTE CHEST SYNDROME"],
    "FLAG_DEATH": [],
    "PT_HAEMOLYSIS": ["HAEMOLYSIS"],
    "COMP_STROKE_CEREBROVASC": [
        "CEREBROVASCULAR ACCIDENT",
        "ISCHAEMIC STROKE",
        "HAEMORRHAGIC STROKE",
        "CEREBRAL INFARCTION",
        "TRANSIENT ISCHAEMIC ATTACK",
    ],
    "PT_INFUSION_RELATED_REACTION": ["INFUSION RELATED REACTION"],
    "PT_HYPERTENSION": ["HYPERTENSION"],
    "COMP_THROMBOEMBOLISM": [
        "PULMONARY EMBOLISM",
        "DEEP VEIN THROMBOSIS",
        "THROMBOSIS",
        "EMBOLISM",
        "VENOUS THROMBOSIS",
        "PORTAL VEIN THROMBOSIS",
    ],
    "PT_EAR_PAIN": ["EAR PAIN"],
    "PT_DENTAL_CARIES": ["DENTAL CARIES"],
}
CONTROL = ["PT_EAR_PAIN", "PT_DENTAL_CARIES"]
COEXPOSURES = {
    "CYP3A_inhibitors": [
        "clarithromycin",
        "itraconazole",
        "ketoconazole",
        "posaconazole",
        "voriconazole",
        "ritonavir",
        "cobicistat",
    ],
    "CYP3A_inducers": [
        "rifampin",
        "rifampicin",
        "carbamazepine",
        "phenytoin",
        "enzalutamide",
        "apalutamide",
        "phenobarbital",
    ],
    "iron_chelators": [
        "deferasirox",
        "deferoxamine",
        "desferrioxamine",
        "deferiprone",
        "exjade",
        "jadenu",
        "desferal",
        "ferriprox",
    ],
    "hydroxyurea": ["hydroxyurea", "hydroxycarbamide", "hydrea", "droxia", "siklos", "xromi"],
}


def matches(entry, words):
    text = " ".join([entry[0], *entry[1], *entry[2]]).upper()
    return any(w.upper() in text for w in words)


def indications(entries, words):
    return any(w in d[3] for d in entries for w in words)


def add_prop(row, prefix, n, total):
    assert 0 <= n <= total
    row[prefix + "_events"] = n
    row[prefix + "_total"] = total
    row[prefix + "_pct"] = 100 * n / total if total else None


def proportion(section, arm, metric, n, total, **extra):
    row = dict(section=section, arm_a=arm, endpoint=metric, **extra)
    add_prop(row, "a", n, total)
    return row


def comparison(section, arm_a, arm_b, era, ep, A, B, E):
    assert not A & B
    a, b = len(A & E), len(B & E)
    row = proportion(
        section,
        arm_a,
        ep,
        a,
        len(A),
        arm_b=arm_b,
        stratum=era,
        exact_terms=" | ".join(ENDPOINTS[ep]) or "seriousnessdeath:1",
    )
    add_prop(row, "b", b, len(B))
    if A and B and (0 < a + b < len(A) + len(B)):
        odds, lo, hi, p, pr = or_and_ci(a, len(A) - a, b, len(B) - b)
        row.update(odds_ratio=odds, ci_lo=lo, ci_hi=hi, fisher_p=p, proportion_ratio=pr)
    return row


def export(name, rows):
    tested = [r for r in rows if r.get("fisher_p") is not None]
    for row, q in zip(
        tested, false_discovery_control([r["fisher_p"] for r in tested]) if tested else []
    ):
        row["bh_q"] = q
    if not rows:
        raise ValueError("No records")
    fields = list(dict.fromkeys(k for r in rows for k in r))
    with (BASE_DIR / name).open("w", newline="") as f:
        w = csv.DictWriter(f, fields)
        w.writeheader()
        w.writerows(rows)


def label_audit():
    rows = []
    for brand in "AQVESME PYRUKYND OXBRYTA ADAKVEO REBLOZYL DROXIA SIKLOS HYDREA ENDARI".split():
        query = urllib.parse.urlencode(
            {
                "search": f'openfda.brand_name.exact:"{brand}"',
                "sort": "effective_time:desc",
                "limit": 100,
            }
        )
        result = fetch_json(API_LABEL + "?" + query)
        matches_ = result["results"]
        if not matches_:
            alternate = urllib.parse.urlencode(
                {
                    "search": f'openfda.brand_name.exact:"{brand.title()}"',
                    "sort": "effective_time:desc",
                    "limit": 100,
                }
            )
            matches_ = fetch_json(API_LABEL + "?" + alternate)["results"]
        if not matches_:
            rows.append(
                dict(brand=brand, status="No matching SPL in openFDA", query=API_LABEL + "?" + query)
            )
            continue
        for r in matches_:
            if r["effective_time"] != matches_[0]["effective_time"]:
                continue
            box = "\n".join(r.get("boxed_warning", []))
            cols = [
                "warnings_and_cautions",
                "adverse_reactions",
                "clinical_pharmacology",
                "pharmacodynamics",
                "precautions",
                "drug_interactions",
                "drug_interactions_table",
                "clinical_studies",
                "mechanism_of_action",
                "nonclinical_toxicology",
                "animal_pharmacology_and_or_toxicology",
                "carcinogenesis_and_mutagenesis_and_impairment_of_fertility",
            ]
            sections = [s for k in cols for s in r.get(k, [])]
            row = dict(
                brand=brand,
                status="SPL available",
                effective_time=r["effective_time"],
                set_id=r["set_id"],
                spl_id=r["id"],
                indications="\n".join(r.get("indications_and_usage", [])),
                has_box=bool(box),
                boxed_warning=box,
                source_url="https://dailymed.nlm.nih.gov/dailymed/drugInfo.cfm?setid=" + r["set_id"],
            )
            for key, pattern in [
                (
                    "liver_rems",
                    r"hepatocellular|transaminas|alkaline phosphatase|restricted program|REMS",
                ),
                ("endocrine_bone", r"aromatase|estradiol|bone mineral density|testosterone"),
                ("abrupt_discontinuation", r"acute hemolysis|abrupt|sudden discontinuation"),
                ("bone_density", r"bone mineral density|bone density"),
                ("aromatase", r"aromatase"),
                ("cyp3a", r"CYP3A"),
            ]:
                sentences = [
                    t
                    for s in sections
                    for t in re.split(r"(?<=[.!?])\s+(?=[A-Z])", s)
                    if re.search(pattern, t, re.I)
                ]
                row[key + "_excerpt"] = " ".join(dict.fromkeys(sentences))
            rows.append(row)
    export("faers_pklr_label_audit.csv", rows)


def case_forensics(reports, subset, drug, label):
    flags = Counter()
    company = Counter()
    signatures = Counter()
    durations = []
    for i in sorted(subset):
        r = reports[i]
        target = [d for d in r["drug"] if matches(d, [drug, *BRANDS[drug]])]
        if target:
            flags["matched_target_drug_entry"] += 1
        for name, col, value in [
            ("target_withdrawn", 4, "1"),
            ("target_suspect", 5, "1"),
            ("target_interacting", 5, "3"),
        ]:
            flags[name] += any(d[col] == value for d in target)
        flags["study_report"] += r["reporttype"] == "2"
        flags["death_flag"] += r["seriousnessdeath"] == "1"
        flags["target_entry_hemoglobinopathy"] += indications(target, SCD + THAL)
        flags["any_entry_hemoglobinopathy"] += indications(r["drug"], SCD + THAL)
        flags["multiple_medicines"] += len({d[0] for d in r["drug"] if d[0]}) > 1
        flags["infection_or_chest_or_crisis"] += bool(
            r["pts"] & {"SEPSIS", "PNEUMONIA", "SICKLE CELL ANAEMIA WITH CRISIS", "ACUTE CHEST SYNDROME"}
        )
        c = (r.get("companynumb") or "").strip()
        if c:
            company[c] += 1
        ds = []
        for d in target:
            start = parse_faers_date(d[6])
            end = parse_faers_date(d[7]) or parse_faers_date(r["receivedate"])
            if start and end and end >= start:
                ds.append((end - start).days)
        if ds:
            durations.append(min(ds))
        # Complete signatures only. Incomplete signatures stay singletons.
        p = r["patient"]
        key = (
            r["occurcountry"],
            p["patientsex"],
            p["patientonsetage"],
            p["patientonsetageunit"],
            tuple(sorted({d[6] for d in target if parse_faers_date(d[6])})),
            tuple(sorted({d[0] for d in r["drug"] if d not in target})),
        )
        if all(key):
            signatures[key] += 1
    flags["company_number_available"] = sum(company.values())
    flags["reports_sharing_exact_company_number"] = sum(n for n in company.values() if n > 1)
    flags["distinct_company_numbers"] = len(company)
    flags["heuristic_clusters_including_singletons"] = len(subset) - sum(
        n - 1 for n in signatures.values()
    )
    flags["dated_duration"] = len(durations)
    rows = [
        proportion("Case forensics", drug, k, n, len(subset), stratum=label) for k, n in flags.items()
    ]
    for r in rows:
        if r["endpoint"] == "dated_duration":
            r["median_start_to_stop_or_receipt_days"] = (
                statistics.median(durations) if durations else None
            )
    return rows


def main():
    label_audit()
    reports, arms, counts = acquire()
    all_ids = set(reports)
    events = {
        ep: (
            {i for i, r in reports.items() if r["seriousnessdeath"] == "1"}
            if ep == "FLAG_DEATH"
            else {i for i, r in reports.items() if r["pts"].intersection(terms)}
        )
        for ep, terms in ENDPOINTS.items()
    }
    strata = {
        "all": all_ids,
        "serious": {i for i, r in reports.items() if r["serious"] == "1"},
        "2022-2026": {i for i, r in reports.items() if r["receivedate"] >= "20220101"},
        "pre_withdrawal": {i for i, r in reports.items() if "20200101" <= r["receivedate"] < "20240925"},
        "post_withdrawal": {i for i, r in reports.items() if r["receivedate"] >= "20240925"},
    }
    for k, words in [("SCD", SCD), ("thalassemia", THAL), ("MDS", MDS)]:
        strata[k] = {i for i, r in reports.items() if indications(r["drug"], words)}
    rows = []
    ddi = []
    for drug, ids in arms.items():
        rows.append(
            proportion(
                "Coverage",
                drug,
                "missed_by_generic_only",
                len(ids) - counts[drug],
                len(ids),
                generic_query=drug_queries(drug)[0],
                full_query=drug_queries(drug)[1],
            )
        )
        rows[-1].update(
            first_received=min(reports[i]["receivedate"] for i in ids),
            last_received=max(reports[i]["receivedate"] for i in ids),
        )
        for metric, sel in [
            ("serious", strata["serious"]),
            ("study", {i for i in ids if reports[i]["reporttype"] == "2"}),
            ("consumer", {i for i in ids if reports[i]["qualification"] == "5"}),
            *((k, strata[k]) for k in ("SCD", "thalassemia", "MDS")),
        ]:
            rows.append(proportion("Metadata", drug, metric, len(ids & sel), len(ids)))
        for name, words in [("SCD", SCD), ("thalassemia", THAL), ("MDS", MDS)]:
            attributed = {
                i
                for i in ids
                if indications(
                    [d for d in reports[i]["drug"] if matches(d, [drug, *BRANDS[drug]])], words
                )
            }
            rows.append(proportion("Metadata", drug, "target_entry_" + name, len(attributed), len(ids)))
        for age, upper in [("under_18", PED_LT18_UPPER), ("under_6", PED_LT6_UPPER)]:
            k = sum(_is_pediatric_report(reports[i], upper) for i in ids)
            q = (
                drug_queries(drug)[1]
                + f" AND receivedate:[19000101 TO {END}] AND "
                + _build_ped_query(upper)
            )
            indexed = request_event(q, limit=1)["meta"]["results"]["total"]
            assert indexed == k, (drug, age, indexed, k)
            rows.append(proportion("Metadata", drug, age, k, len(ids)))
    for a, b in combinations(arms, 2):
        rows.append(
            proportion("Overlap", a, "any_report_both", len(arms[a] & arms[b]), len(arms[a]), arm_b=b)
        )
    for brand in ["AQVESME", "PYRUKYND"]:
        arms[brand] = {i for i in arms["mitapivat"] if any(brand in d[0] for d in reports[i]["drug"])}
        rows.append(
            proportion(
                "Metadata", "mitapivat", "explicit_" + brand, len(arms[brand]), len(arms["mitapivat"])
            )
        )

    def compare(a, b, eras, endpoints):
        for era in eras:
            A = (arms[a] - arms[b]) & strata[era]
            B = (arms[b] - arms[a]) & strata[era]
            for ep in endpoints:
                rows.append(comparison("Comparison", a, b, era, ep, A, B, events[ep]))

    mito = list(ENDPOINTS)[:8] + CONTROL
    for b in ["voxelotor", "crizanlizumab", "luspatercept", "hydroxyurea", "L-glutamine"]:
        compare("mitapivat", b, ["all", "serious", "2022-2026"], mito)
    for b in ["hydroxyurea", "luspatercept"]:
        compare("mitapivat", b, ["thalassemia", "SCD"], mito)
    compare("AQVESME", "PYRUKYND", ["all", "serious", "2022-2026"], mito)
    for b in ["hydroxyurea", "L-glutamine", "crizanlizumab", "mitapivat"]:
        compare(
            "voxelotor",
            b,
            ["all", "SCD", "pre_withdrawal", "post_withdrawal"],
            list(ENDPOINTS)[8:13] + CONTROL,
        )
    # Both arms must report SCD, including in each withdrawal era.
    for era in ("pre_withdrawal", "post_withdrawal"):
        strata[era + "_SCD"] = strata[era] & strata["SCD"]
    for b in ["hydroxyurea", "L-glutamine", "crizanlizumab", "mitapivat"]:
        compare(
            "voxelotor",
            b,
            ["pre_withdrawal_SCD", "post_withdrawal_SCD"],
            list(ENDPOINTS)[8:13] + CONTROL,
        )
    for ep in list(ENDPOINTS)[8:13] + CONTROL:
        ids = arms["voxelotor"]
        rows.append(
            comparison(
                "Era comparison",
                "voxelotor post",
                "voxelotor pre",
                "receipt era",
                ep,
                ids & strata["post_withdrawal"],
                ids & strata["pre_withdrawal"],
                events[ep],
            )
        )
    compare(
        "crizanlizumab",
        "hydroxyurea",
        ["all", "SCD"],
        ["PT_INFUSION_RELATED_REACTION", "PT_SICKLE_CELL_CRISIS"] + CONTROL,
    )
    compare(
        "luspatercept",
        "mitapivat",
        ["all", "thalassemia", "MDS"],
        ["COMP_THROMBOEMBOLISM", "PT_HYPERTENSION"] + CONTROL,
    )
    arms["ENDARI"] = {
        i for i in arms["L-glutamine"] if any("ENDARI" in d[0] for d in reports[i]["drug"])
    }
    # Exclude any glutamine co-report from the voxelotor group even in this explicit-brand comparison.
    for era in ["all", "SCD", "pre_withdrawal", "post_withdrawal"]:
        for ep in list(ENDPOINTS)[8:13] + CONTROL:
            rows.append(
                comparison(
                    "Brand sensitivity",
                    "voxelotor",
                    "ENDARI",
                    era,
                    ep,
                    (arms["voxelotor"] - arms["L-glutamine"]) & strata[era],
                    (arms["ENDARI"] - arms["voxelotor"]) & strata[era],
                    events[ep],
                )
            )
    lu = arms["luspatercept"]
    t = lu & strata["thalassemia"]
    m = lu & strata["MDS"]
    for ep in ["COMP_THROMBOEMBOLISM", "PT_HYPERTENSION"] + CONTROL:
        rows.append(
            comparison(
                "Indication comparison",
                "luspatercept thalassemia",
                "luspatercept MDS",
                "indication",
                ep,
                t - m,
                m - t,
                events[ep],
            )
        )
    for drug in ("mitapivat", "voxelotor"):
        ids = arms[drug]
        for name, words in COEXPOSURES.items():
            co = {i for i in ids if any(matches(d, words) for d in reports[i]["drug"])}
            ddi.append(proportion("Co-reporting", drug, name, len(co), len(ids)))
            ddi.extend(case_forensics(reports, co, drug, "with_" + name))
            for ep in ["COMP_HEPATOTOX", "COMP_ACUTE_HEMOLYSIS", "FLAG_DEATH"] + CONTROL:
                ddi.append(
                    comparison(
                        "DDI comparison",
                        drug + " with " + name,
                        drug + " without " + name,
                        "all",
                        ep,
                        co,
                        ids - co,
                        events[ep],
                    )
                )
        for ep in ["COMP_HEPATOTOX", "FLAG_DEATH", "PT_SICKLE_CELL_CRISIS"]:
            ddi.extend(case_forensics(reports, ids & events[ep], drug, ep))
    export("faers_pklr_results.csv", rows)
    export("faers_pklr_ddi.csv", ddi)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--self-test", action="store_true")
    if parser.parse_args().self_test:
        run_self_test()
    else:
        main()
