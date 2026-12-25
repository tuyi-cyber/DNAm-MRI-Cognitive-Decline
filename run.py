"""Build a new private analysis tree. Run from an untouched checkout."""
from pathlib import Path
import argparse, csv, hashlib, os, shutil, subprocess, sys

repo = Path(__file__).resolve().parent
def digest(f):
    with f.open('rb') as handle:
        return hashlib.file_digest(handle,'sha256').hexdigest()

def copy(src,dst):
    if src.is_symlink() or not src.is_file():
        raise ValueError(f'Missing regular file: {src.name}')
    dst.parent.mkdir(parents=True,exist_ok=True)
    if dst.exists():
        raise FileExistsError(dst.name)
    shutil.copyfile(src,dst)

def prepare(inputs, work):
    manifest = {
        "interval_sensitivity_results.csv": "6bfa9ce49a5ffc7a20107fd8c662acd702f8cfabfb9c82c6aeb3788157769a9c",
        "AD_pathology_structural_MRI_adjustment_results.csv": "87fdc2b22f018f58061e6038ae33f4f0c7056a9d1fdcfe69795466225607f173",
        "DNAm_clock_LMM_results.csv": "fccd7bd8c9cc69681f6511a00151fcb7a602764a986f884036443c360ddcbd04",
        "joint_MRI_pairwise_three_marker_LMM_results.csv": "7fb797d89834342ce888e5b721a0edd64be557abe4d3ed5f1d0471eac6a168f6",
        "matched_BAG_and_FA_provenance.csv": "00d5c98122f4fc843a7f3c7dae9fe51a826182e6288d0e11014355627cfe4e86",
        "MRI_marker_LMM_results.csv": "8bea863b24a29778c1a4431366c1d4c58dbc93e49a9459b3503e85b2faa81be6",
        "scanner_adjusted_lmm_results_corrected.csv": "9adb51644e500202b48f0899790afe6ebbf6226bae3360e0afc1091237ac8c72",
        "00_inputs/adni_total_rebuilt_post_imaging_cognition_outcome_long.csv": "73e4c044003cf1bd2821b0344a3a18ed2a0faad51140dc36e7ac529c06d07e44",
        "00_inputs/adni_total_rebuilt_subject_anchor_dxsum_fixed5.csv": "9e7b4ddfe225bd76bec04ce424fe0c06dc7567cb950115b6399523cd446905a4",
        "00_inputs/rerun_subject_covariates_dxsum_three_imaging_fixed5.csv": "860bbfc0c80eec805ffa4143b27543e394be8a86e1c5a471efbe0c6b8cba6eb5",
        "00_inputs/previous_rerun_tables/rerun_subject_covariates_dxsum_three_imaging.csv": "860bbfc0c80eec805ffa4143b27543e394be8a86e1c5a471efbe0c6b8cba6eb5",
        "archived_inputs/anchor.csv": "9e7b4ddfe225bd76bec04ce424fe0c06dc7567cb950115b6399523cd446905a4",
        "archived_inputs/biomarkers.csv": "8ccf870e09e9d0acf45eae8777ecd4abaa3a6187c0973214ea5a075636a3ee62",
        "archived_inputs/main_cov.csv": "860bbfc0c80eec805ffa4143b27543e394be8a86e1c5a471efbe0c6b8cba6eb5",
        "archived_inputs/main_long.csv": "73e4c044003cf1bd2821b0344a3a18ed2a0faad51140dc36e7ac529c06d07e44",
        "archived_inputs/old_anchor.csv": "888bd65883b1fe46062d02179a598d32d9ba7962ef36932ddb930074c97b342e",
        "archived_inputs/old_cov.csv": "5c87d43ac6628085bd6c897db38a9f4d7d01377cb04458528d0e829ead4a4713",
        "archived_inputs/old_long.csv": "516a4e51e7315899743b6fe38c065fd52f50100f3fa0542fce8831bd2db42f98",
        "archived_inputs/oof.csv": "30a7fe0ec5667fbd1908f4f5fbc8c28bcb93ae989a356cdfcbd19a6ff612bfc5",
        "archived_inputs/scanner.csv": "52f0c1310afb98839cd940e6fa5c1a9cc2114a880baa0f689f384b8da62fff8f"
}
    for key,expected in manifest.items():
        f=inputs/key
        if not f.is_file() or f.resolve()!=f or digest(f)!=expected:
            raise ValueError('Missing or wrong frozen version: '+key)
    for sub in ['analysis','figures']:
        for f in (repo/sub).rglob('*'):
            if f.is_symlink():
                raise ValueError('Source links are unsupported')
            if f.suffix in {'.R','.py'}:
                copy(f,work/f.relative_to(repo))
    for k in manifest:
        copy(inputs/k,work/'data'/k)
    data=work/'data'
    a=work/'analysis'
    root=a/'02_frames/results/restricted'
    for f in (data/'archived_inputs').glob('*.csv'):
        copy(f,root/'archived_inputs'/f.name)
    copy(data/'matched_BAG_and_FA_provenance.csv',root/'matched_BAG_and_FA_provenance.csv')
    for folder in a.iterdir():
        if folder.is_dir():
            for n in ['results','logs','checkpoints']:
                (folder/n).mkdir(exist_ok=True)
    primary=a/'01_submission/02_model_outputs/final_rebuilt_focused_BAG_FWF_PSMD_DNAm'
    rows=[]
    for k in ['DNAm_clock','MRI_marker']:
        f=data/(k+'_LMM_results.csv')
        copy(f,primary/f.name)
        with f.open(encoding='utf-8-sig') as stream:
            rows.extend(v for v in csv.DictReader(stream) if v['outcome'] in ('cdr_cdrsb','cog_ADNI_MEM'))
    if len(rows)!=22 or len({(r['outcome'],r['marker_var']) for r in rows})!=22:
        raise ValueError('Incomplete reference grid')
    with (root/'ref.csv').open('x',newline='') as stream:
        out=csv.DictWriter(stream,fieldnames=rows[0].keys())
        out.writeheader()
        out.writerows(rows)
    with (root.parent/'source_manifest.csv').open('x',newline='') as stream:
        out=csv.writer(stream)
        out.writerows([['role','relative_path'],['main_ref','ref.csv']])
        for key,name in [('joint_ref','joint_MRI_pairwise_three_marker_LMM_results.csv'),('scan_ref','scanner_adjusted_lmm_results_corrected.csv')]:
            copy(data/name,root/name)
            out.writerow([key,name])
    return data,a,root,primary

def main():
    if not __debug__ or os.environ.get("PYTHONOPTIMIZE"):
        raise RuntimeError("Python assertions must be enabled")
    cli=argparse.ArgumentParser()
    cli.add_argument('inputs',type=Path)
    cli.add_argument('work',type=Path)
    cli.add_argument('--plots',action='store_true')
    cli.add_argument('--cv',action='store_true')
    cli.add_argument('--lmer',action='store_true')
    args=cli.parse_args()
    src=args.inputs.resolve(strict=True)
    work=args.work.resolve()
    if work.exists() or work.is_relative_to(repo) or work.is_relative_to(src) or src.is_relative_to(repo):
        cli.error('Choose an existing external input folder and a new, separate output path')
    os.umask(0o077)
    work.mkdir(parents=True)
    data,a,base,primary=prepare(src,work)
    tmp=work
    if " " in str(work):
        import tempfile
        if not os.environ.get("TMPDIR"): cli.error("Set a private TMPDIR without spaces")
        tmp=Path(os.environ["TMPDIR"]).resolve(strict=True)
        if " " in str(tmp) or tmp.is_relative_to(repo) or tmp.is_relative_to(src):
            cli.error("Set TMPDIR to a separate private path without spaces")
        tmp=Path(tempfile.mkdtemp(dir=tmp))
    os.environ.update(BASE=str(base),PRIMARY=str(primary),TMPDIR=str(tmp),MPLCONFIGDIR=str(work/'mpl'),PYTHONDONTWRITEBYTECODE='1')
    def run(cwd,script,*parameters):
        command=[sys.executable,'-B'] if str(script).endswith('.py') else ['Rscript','--vanilla']
        print('Running',script,flush=True)
        subprocess.run(command+[script,*parameters],cwd=cwd,check=True)
    entry, = (a/"01_submission").glob("final*R")
    run(work,entry,data,work/'profile','profile')
    run(work,entry,data,work/'clinical','clinical')
    run(a,'02_frames/scripts/prepare_frames.R','02_frames')
    run(a,'02_frames/scripts/aux_numeric_checks.R','02_frames')
    run(a,'02_frames/scripts/fit_original.R','02_frames','archive_branch_v4')
    run(a,'02_frames/diagnostics.py','02_frames/results')
    run(a,'02_frames/scripts/retained.R','02_frames',data)
    run(a,'09_baseline/table1.py','02_frames','09_baseline')
    run(a,'09_baseline/pearson.R','02_frames','09_baseline')
    run(a,'09_baseline/age.R','02_frames',primary,'09_baseline')
    run(a,'08_common/common.R','02_frames','01_submission','08_common/results')
    run(a,'08_common/select.R','08_common/results')
    if args.plots:
        fig=work/'plots'
        fig.mkdir()
        copy(base/'baseline232.csv',data/'baseline232.csv')
        for k in ['inputs','figure2','figure3']:
            run(fig,work/'figures'/(k+'.py'),*([data] if k=='inputs' else []))
    if args.cv:
        cv=work/'scores'
        cv.mkdir()
        di=data/'00_inputs'
        copy(di/'previous_rerun_tables/rerun_subject_covariates_dxsum_three_imaging.csv',di/'rerun_subject_covariates_dxsum_three_imaging.csv')
        os.environ.update(DEMENTIA_BASE_MODEL='reduced',DEMENTIA_AUDIT_DATA_DIR=str(di),DEMENTIA_AUDIT_OUT_DIR=str(cv),FROZEN_OOF=str(base/'archived_inputs/oof.csv'))
        for k in ['audit_incident_dementia_prediction','auc','third_contrast']:
            run(a/'07_auc','scripts/'+k+'.R',*(['--scores-only'] if k.startswith('audit') else []))
    if args.lmer:
        run(work,entry,data,work/'lmer','lmer')
    print('Completed requested steps. Inspect diagnostics and compare against the versioned references.')
if __name__=='__main__':
    main()
