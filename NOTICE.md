# Software and data sources

The reconstruction uses NumPy, pandas and SciPy. Install them from their maintainers. None of their distributions is bundled. The evaluator uses the Python standard library. Code and data have separate terms. Study-generated numerical records are separately licensed under CC BY 4.0.

The trials used LIBERO, robosuite 1.4.0, MuJoCo 2.3.1 and LeRobot 0.4.4. The policy checkpoints were Harrysunshine/libero-act-sim-goal and lerobot/smolvla_libero. Scorers were robometer/Robometer-4B (Liang et al., https://doi.org/10.15607/RSS.2026.XXII.140) and teetone/RoboReward-4B (Lee et al., https://arxiv.org/abs/2601.00675, https://huggingface.co/teetone/RoboReward-4B, https://creativecommons.org/licenses/by/4.0/). The scores are trial outputs. The upstream checkpoints have not been repackaged or modified here. See numeric/WEIGHTS_CHECK.csv and numeric/WEIGHT_DOWNLOAD.csv for content hashes. Fetch a model card at https://huggingface.co/ followed by the repository identifier.

See https://creativecommons.org/licenses/by/4.0/ for the terms covering RoboReward-4B. The upstream software, task definitions, textures, fonts and models remain with their respective providers. No rights to the simulation scenes, camera images or model files are conveyed.
