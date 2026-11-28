"""Publishing is optional: the dataset folder that `build` writes is the product. These commands copy it to (or
from) a Hugging Face dataset repository of your choice.

    lvk-catalogue publish  --repo-id <namespace>/<name> [--out DIR] [--revision BRANCH] [--tag v1.0] [--public]
    lvk-catalogue download --repo-id <namespace>/<name> [--revision v1.0] --out DIR

publish validates the folder first (and refuses if validation fails), creates the repository if it does not exist
(private unless --public), uploads with huggingface_hub's upload_large_folder, or in huggingface_hub 2.x upload_folder, which splits large
folders into several commits (both resumable: re-run after an interruption), and tags the uploaded revision. Authentication is huggingface_hub's (`hf auth login` or HF_TOKEN).
"""
import time
from pathlib import Path


def publish(S, repo_id, tag=None, public=False, log=print, skip_validate=False, revision=None):
    """upload S.out to repo_id (branch `revision`, default main; created from main if missing), then tag it"""
    from huggingface_hub import HfApi
    if not skip_validate:
        from .validate import run as validate
        n = validate(S, require_plots=True)
        if n:
            raise SystemExit(f"validation failed ({n}); not publishing")
    api = HfApi()
    if not api.repo_exists(repo_id, repo_type="dataset"):          # (a token scoped to one repo cannot call create_repo)
        api.create_repo(repo_id, repo_type="dataset", private=not public)
    if revision and revision != "main":
        api.create_branch(repo_id, branch=revision, repo_type="dataset", exist_ok=True)
    t0 = time.time()
    ignore = [".cache/**", "**/.cache/**", "**/*.tmp", "**/*.part"]
    if hasattr(api, "upload_large_folder"):          # huggingface_hub 0.x / 1.x
        api.upload_large_folder(repo_id=repo_id, folder_path=str(S.out), repo_type="dataset", revision=revision,
                                num_workers=max(1, min(S.threads, 8)), ignore_patterns=ignore)
    else:                                            # 2.x: upload_folder splits large folders into commits and resumes
        api.upload_folder(repo_id=repo_id, folder_path=str(S.out), repo_type="dataset", revision=revision,
                          ignore_patterns=ignore, delete_patterns=["events/**"],   # the repo's events mirror the folder's
                          commit_message=f"lvk-catalogue publish ({S.out.name})")
    dt = time.time() - t0
    log(f"publish: uploaded {S.out} to {repo_id}@{revision or 'main'} in {dt / 60:.1f} min")
    if tag:
        info = api.dataset_info(repo_id, revision=revision)
        api.create_tag(repo_id, tag=tag, repo_type="dataset", revision=info.sha, exist_ok=False)
        log(f"publish: tagged {repo_id}@{info.sha[:12]} as {tag}")
    return dt


def download(repo_id, out, revision=None, threads=8, log=print):
    from huggingface_hub import snapshot_download
    out = Path(out)
    t0 = time.time()
    snapshot_download(repo_id, repo_type="dataset", revision=revision, local_dir=str(out), max_workers=threads)
    dt = time.time() - t0
    log(f"download: {repo_id}@{revision or 'main'} -> {out} in {dt / 60:.1f} min")
    return dt
