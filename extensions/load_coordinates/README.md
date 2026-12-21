# Sign convention for the tower load channels

Run `python -B extensions/load_coordinates/station_load_changes.py` from the repository root with Python 3.10 or later. The script uses the standard library. It replaces the adjacent `station_load_changes.csv` by default. Use `--output PATH` to specify another CSV file and `--root PATH` to select a different data root.

The six zero-yaw records cover start-up (DLC 3.1) and normal shutdown (DLC 4.1) at 3, 12 and 20 m/s. The script reads the signed bending moment My and shear force Fx at 11.5 m from the original tower histories under `data/source_originals`. It identifies both channels by their headers and converts N m to kN m and N to kN.

Each row reports the arithmetic means of the first and last n samples and their difference (last minus first). The main calculation uses 200 samples per window at 0.05 s intervals. Windows of 100 and 400 samples assess sensitivity to this choice. The two changes describe the direction of the recorded loads. The station shear and the equivalent hub thrust used to enter the response tables are distinct quantities.
