# Physics-based Guitar Simulator

This project adapts a vibrating-string model from piano simulation to guitar playing. Each string is a damped one-dimensional wave system updated with a finite-difference method. A pluck starts the vibration; a fret acts as an internal fixed boundary that shortens the vibrating segment and changes pitch.

The simulator schedules notes as chords, arpeggios, and picking patterns, then combines the string motions into a short musical passage. The report examines the generated waveforms and how fretting and playing pattern affect the sound.

**Run:** Open this folder in MATLAB and execute `guitar.m`. See the [report](report.pdf) for equations and results.
