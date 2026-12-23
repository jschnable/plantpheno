import json
import subprocess
import sys

import pytest


def test_stdio(database, monkeypatch):
    from pathlib import Path

    monkeypatch.setenv("PYTHONPATH", str(Path(__file__).resolve().parents[1] / "src"))
    pytest.importorskip("mcp")
    import jsonschema

    calls = {
        "get_release_info": {},
        "lookup_gene": {"term": "tb1", "species": "maize"},
        "search_functions": {"query": "branching", "limit": 1},
        "interval_candidates": {"species": "maize", "chromosome": "1", "start": 10, "end": 20},
        "get_orthologs": {"term": "tb1", "species": "maize"},
        "annotate_gene_list": {"gene_ids": ["tb1", "shared"], "species": "maize", "ortholog_species": []},
    }
    with subprocess.Popen(
        [sys.executable, "-m", "plantpheno.cli", "mcp"], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True
    ) as proc:

        def send(method, params, identifier=None):
            message = {"jsonrpc": "2.0", "method": method, "params": params}
            if identifier is not None:
                message["id"] = identifier
            print(json.dumps(message), file=proc.stdin, flush=True)
            if identifier is not None:
                reply = json.loads(proc.stdout.readline())
                assert reply["id"] == identifier and "result" in reply, reply
                return reply["result"]

        try:
            send(
                "initialize",
                {
                    "protocolVersion": "2025-06-18",
                    "capabilities": {},
                    "clientInfo": {"name": "test", "version": "1"},
                },
                1,
            )
            send("notifications/initialized", {})
            schemas = {t["name"]: t for t in send("tools/list", {}, 2)["tools"]}
            assert calls.keys() == schemas.keys()
            assert schemas["annotate_gene_list"]["inputSchema"]["properties"]["gene_ids"]["maxItems"] == 500
            assert schemas["interval_candidates"]["inputSchema"]["properties"]["start"]["minimum"] == 1
            assert schemas["search_functions"]["inputSchema"]["properties"]["limit"]["maximum"] == 100
            for i, (name, args) in enumerate(calls.items(), 3):
                schema = schemas[name]
                jsonschema.validate(args, schema["inputSchema"])
                result = send("tools/call", {"name": name, "arguments": args}, i)
                assert not result.get("isError") and result["content"], result
                if "outputSchema" in schema:
                    jsonschema.validate(result["structuredContent"], schema["outputSchema"])
                assert ("v4.0" if i == 3 else "Zm00001eb054440" if i != 5 else "branching") in str(result)
        finally:
            proc.stdin.close()
            proc.wait(timeout=15)
