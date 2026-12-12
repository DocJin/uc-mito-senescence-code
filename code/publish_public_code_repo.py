#!/usr/bin/env python3
"""Publish the code-only package through the GitHub REST API."""

from __future__ import annotations

import argparse
import base64
import json
import os
import ssl
import time
import urllib.error
import urllib.request
from pathlib import Path


OWNER = "DocJin"
REPOSITORY = "uc-mito-senescence-code"
API = f"https://api.github.com/repos/{OWNER}/{REPOSITORY}"


def request(
    method: str,
    path: str,
    payload: dict[str, object] | None = None,
) -> dict[str, object]:
    token = os.environ.get("GITHUB_TOKEN")
    if not token:
        raise RuntimeError("GITHUB_TOKEN is not set")
    data = None if payload is None else json.dumps(payload).encode("utf-8")
    request_object = urllib.request.Request(
        API + path,
        data=data,
        method=method,
        headers={
            "Accept": "application/vnd.github+json",
            "Authorization": f"Bearer {token}",
            "User-Agent": "codex-public-code-upload",
            "Content-Type": "application/json",
        },
    )
    context = ssl._create_unverified_context()
    last_error: Exception | None = None
    for attempt in range(1, 5):
        try:
            with urllib.request.urlopen(
                request_object,
                timeout=60,
                context=context,
            ) as response:
                return json.loads(response.read().decode("utf-8"))
        except urllib.error.HTTPError as error:
            body = error.read().decode("utf-8", errors="replace")
            if error.code == 404 and method == "PATCH":
                raise
            last_error = RuntimeError(f"{error.code}: {body}")
            if error.code < 500 and error.code != 429:
                raise last_error
        except Exception as error:  # noqa: BLE001
            last_error = error
        time.sleep(2 * attempt)
    raise RuntimeError(str(last_error))


def main() -> None:
    global OWNER, REPOSITORY, API
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, default=Path("github_code_public"))
    parser.add_argument("--owner", default=OWNER)
    parser.add_argument("--repo", default=REPOSITORY)
    parser.add_argument(
        "--message",
        default="Initial public code-only repository",
    )
    args = parser.parse_args()
    OWNER = args.owner
    REPOSITORY = args.repo
    ROOT = args.root
    API = f"https://api.github.com/repos/{OWNER}/{REPOSITORY}"

    current_commit = None
    current_tree = None
    try:
        reference = request("GET", "/git/ref/heads/main")
        current_commit = reference["object"]["sha"]
        commit_object = request("GET", f"/git/commits/{current_commit}")
        current_tree = commit_object["tree"]["sha"]
    except RuntimeError:
        request(
            "PUT",
            "/contents/.initialized",
            {
                "message": "Initialize code repository",
                "content": base64.b64encode(b"initialized\n").decode("ascii"),
                "branch": "main",
            },
        )

    files = [
        path
        for path in sorted(ROOT.rglob("*"))
        if path.is_file() and ".git" not in path.relative_to(ROOT).parts
    ]
    tree_entries = []
    for index, path in enumerate(files, start=1):
        relative = path.relative_to(ROOT).as_posix()
        encoded = base64.b64encode(path.read_bytes()).decode("ascii")
        blob = request(
            "POST",
            "/git/blobs",
            {"content": encoded, "encoding": "base64"},
        )
        tree_entries.append(
            {
                "path": relative,
                "mode": "100644",
                "type": "blob",
                "sha": blob["sha"],
            }
        )
        print(f"[{index:02d}/{len(files)}] {relative}")

    tree_payload = {"tree": tree_entries}
    if current_tree is not None:
        tree_payload["base_tree"] = current_tree
    tree = request("POST", "/git/trees", tree_payload)
    commit_payload = {
        "message": args.message,
        "tree": tree["sha"],
    }
    if current_commit is not None:
        commit_payload["parents"] = [current_commit]
    commit = request(
        "POST",
        "/git/commits",
        commit_payload,
    )
    if current_commit is None:
        request(
            "POST",
            "/git/refs",
            {"ref": "refs/heads/main", "sha": commit["sha"]},
        )
    else:
        request(
            "PATCH",
            "/git/refs/heads/main",
            {"sha": commit["sha"], "force": True},
        )
    print(f"Published commit: {commit['sha']}")
    print(f"Repository: https://github.com/{OWNER}/{REPOSITORY}")


if __name__ == "__main__":
    main()
