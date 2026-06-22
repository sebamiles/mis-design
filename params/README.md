# AlphaFold2 Parameters

Place AlphaFold2 model parameters in this directory.

Download from: https://github.com/google-deepmind/alphafold

Required files (for ColabDesign / ProteinMPNN scoring):
- `params_model_1_ptm.npz`
- `params_model_2_ptm.npz`  
- `params_model_3_ptm.npz`
- `params_model_4_ptm.npz`
- `params_model_5_ptm.npz`

After downloading, run:
```bash
touch done.txt
```

This file signals to the pipeline that parameters are available.
