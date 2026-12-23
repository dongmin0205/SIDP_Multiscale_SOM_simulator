"""Regenerate configs/*.yaml from the package defaults and the DFT table.

    python tools/make_configs.py
"""
from pathlib import Path

from sidp import SIDPConfig, tri_layer
from sidp.compositions import DFT_DATA, composition_config
from sidp.config import save_config

root = Path(__file__).resolve().parents[1] / "configs"
(root / "compositions").mkdir(parents=True, exist_ok=True)
for In in DFT_DATA:
    save_config(composition_config(In), root / "compositions" / f"In{In:g}.yaml")
single = composition_config(11.0)
single.name = "single_layer_In11"
save_config(single, root / "single_layer.yaml")
ml = SIDPConfig.from_dict(single.to_dict())
ml.device.layers = tri_layer(0.8, 0.2)
ml.name = "multilayer"
save_config(ml, root / "multilayer.yaml")
ml.device.width_cells = 10
ml.name = "multilayer_10nm"
save_config(ml, root / "multilayer_10nm.yaml")
print("written to", root)
