import os
import pickle
from datetime import datetime
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("LOKY_MAX_CPU_COUNT", "1")

from federated_topic_score.config import make_config
from federated_topic_score.experiments import run_experiments
from federated_topic_score.methods import summarize_results
from federated_topic_score.plots import (
    save_appendix_figures,
    save_paper_figures,
)


script_dir = Path(__file__).resolve().parent
mode = os.getenv("SIM_MODE", "pilot")
run_lda = os.getenv("RUN_LDA", "true").lower() in {"true", "t", "1", "yes"}
experiments_env = os.getenv("SIM_EXPERIMENTS", "all")
experiments = (
    "all" if experiments_env == "all" else experiments_env.split(",")
)

cfg = make_config(mode, run_lda=run_lda)
local_rank_extra = os.getenv("LOCAL_RANK_EXTRA", "")
if local_rank_extra:
    cfg["local_rank"] = None
    cfg["local_rank_extra"] = int(local_rank_extra)

output_dir = script_dir / "outputs"
output_dir.mkdir(parents=True, exist_ok=True)

print(f"Mode: {cfg['mode']}")
print(f"Run Federated LDA: {cfg['run_lda']}")
if cfg["local_rank"] is None:
    print(f"Federated local upload rank: K + {cfg['local_rank_extra']}")
else:
    print(f"Federated local upload rank: {cfg['local_rank']}")
print(f"Base seed: {cfg['base_seed']}")

results = run_experiments(cfg, experiments)
summary = summarize_results(results)
stamp = datetime.now().strftime("%Y%m%d_%H%M%S")

results.to_csv(
    output_dir / f"simulation_results_{cfg['mode']}_{stamp}.csv",
    index=False,
)
summary.to_csv(
    output_dir / f"simulation_summary_{cfg['mode']}_{stamp}.csv",
    index=False,
)
with open(
    output_dir / f"simulation_results_{cfg['mode']}_{stamp}.pkl", "wb"
) as handle:
    pickle.dump({"config": cfg, "results": results, "summary": summary}, handle)

save_paper_figures(summary, output_dir, cfg["mode"], stamp)
save_appendix_figures(summary, output_dir, cfg["mode"], stamp)
print(f"Done. Outputs written to: {output_dir}")
