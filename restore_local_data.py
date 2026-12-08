"""Restore required local CSVs from the original submission ZIP; never commit these data."""
from pathlib import Path
import sys, zipfile

FILES = ['results/combined_dsp_test.csv', 'results/combined_dsp_train.csv', 'results/combined_dsp_val.csv', 'results/frequency_features_test_filtered.csv', 'results/frequency_features_train_filtered.csv', 'results/frequency_features_val_clean.csv', 'results/time_features.csv', 'shared/recording_manifest_with_splits.csv']

def main():
    if len(sys.argv) != 2:
        raise SystemExit('Usage: python restore_local_data.py path/to/original_submission.zip')
    root = Path(__file__).resolve().parent
    with zipfile.ZipFile(sys.argv[1]) as archive:
        for rel in FILES:
            data = archive.read('CirCor_DSP_Final_Submission/' + rel)
            target = root / rel
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(data)
    print('Local feature tables and manifest restored. Keep them out of Git.')

if __name__ == '__main__':
    main()
