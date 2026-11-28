function result = guitar_requested_tab()
%GUITAR_REQUESTED_TAB Build a new guitar score from the provided tab image.
%   This file does not modify any existing project files. It keeps the
%   vibrating-string finite-difference idea from string.pdf / guitar.m, and
%   only rewrites the musical event list so the simulation follows the
%   pictured row:
%       Dm7 | Dm7/G | Cmaj7 | Am7 | Dm7 | Dm7/G
%
%   Assumptions used to turn the image into events:
%   - Open-position chord shapes are used.
%   - Right hand is transcribed directly from the tab image as a sequence of
%     single plucks plus muted "x" rake events.
%   - A mute event is rendered as a short, heavily damped treble-string rake.

    song = build_requested_song();
    events = compile_song(song);
    config = default_config();
    [audio, time] = simulate_song(events, config);

    result.audio = audio;
    result.time = time;
    result.sampleRate = config.sampleRate;
    result.events = events;
    result.config = config;

    soundsc(audio, config.sampleRate);

    figure('Name', 'Requested Guitar Tab');
    plot(time, audio, 'k-');
    xlabel('time (s)');
    ylabel('sound sample');
    title('Simulated waveform for requested tab');
    grid on;
end


function song = build_requested_song()
% Chord frets are stored in standard guitar order [6 5 4 3 2 1].
% These shapes are an open-position reading of the provided image.

    cmaj7 = make_chord('Cmaj7', [-1 3 2 0 0 0]);
    dm7 = make_chord('Dm7', [-1 -1 0 2 1 1]);
    dm7g = make_chord('Dm7/G', [3 -1 0 2 1 1]);
    am7 = make_chord('Am7', [-1 0 2 0 1 0]);

    dtpluck = 0.18;
    barGap = 0.10;
    tcursor = 0.00;

    song(1) = make_pattern_section( ...
        'Dm7', tcursor, dm7, [4 3 2 0 0], dtpluck, [0.84 0.70 0.66 0.24 0.22], [0.18 0.20 0.22 0.90 0.92]);
    tcursor = advance_cursor(song(1), barGap);

    song(2) = make_pattern_section( ...
        'Dm7/G', tcursor, dm7g, [6 3 2 0 0], dtpluck, [0.88 0.72 0.68 0.24 0.22], [0.16 0.20 0.22 0.90 0.92]);
    tcursor = advance_cursor(song(2), barGap);

    song(3) = make_pattern_section( ...
        'Cmaj7', tcursor, cmaj7, [5 3 2 0 0], dtpluck, [0.84 0.70 0.66 0.24 0.22], [0.18 0.20 0.22 0.90 0.92]);
    tcursor = advance_cursor(song(3), barGap);

    song(4) = make_pattern_section( ...
        'Am7', tcursor, am7, [5 3 2 0 0 2], dtpluck, [0.82 0.70 0.68 0.24 0.22 0.64], [0.18 0.20 0.22 0.90 0.92 0.24]);
    tcursor = advance_cursor(song(4), barGap);

    song(5) = make_pattern_section( ...
        'Dm7 repeat', tcursor, dm7, [4 3 2 0 0], dtpluck, [0.84 0.70 0.66 0.24 0.22], [0.18 0.20 0.22 0.90 0.92]);
    tcursor = advance_cursor(song(5), barGap);

    song(6) = make_pattern_section( ...
        'Dm7/G repeat', tcursor, dm7g, [6 3 2 0 0], dtpluck, [0.88 0.72 0.68 0.24 0.22], [0.16 0.20 0.22 0.90 0.92]);
end


function tnext = advance_cursor(section, barGap)
    tnext = section.tstart + sum(section.dtpluck) + barGap;
end


function config = default_config()
    config.nstrings = 6;
    config.length = 0.65;
    config.gridPoints = 161;
    config.dx = config.length / (config.gridPoints - 1);
    config.maxFret = 18;
    config.sampleRate = 8192;
    config.openFreq = [82.41 110.00 146.83 196.00 246.94 329.63];
    config.mass = ones(1, config.nstrings);
    config.tau = [4.0 3.6 3.2 2.8 2.4 2.0];
end


function [audio, time] = simulate_song(events, config)
    nmax = length(events.tnote);
    if nmax == 0
        audio = [];
        time = [];
        return
    end

    validate_events(events, config);

    T = zeros(1, config.nstrings);
    R = zeros(1, config.nstrings);
    dtmax = zeros(1, config.nstrings);

    for i = 1:config.nstrings
        T(i) = config.mass(i) * (2 * config.length * config.openFreq(i))^2;
        R(i) = (2 * config.mass(i) * config.length^2) / (config.tau(i) * pi^2);
        dtmax(i) = -R(i) / T(i) + sqrt((R(i) / T(i))^2 + config.dx^2 / (T(i) / config.mass(i)));
    end

    nskip = ceil(1 / (config.sampleRate * min(dtmax)));
    dt = 1 / (config.sampleRate * nskip);
    tmax = events.tnote(end) + 4.0;
    clockmax = ceil(tmax / dt);

    H = zeros(config.nstrings, config.gridPoints);
    V = zeros(config.nstrings, config.gridPoints);
    activeFret = -ones(config.nstrings, 1);

    audio = zeros(1, ceil(clockmax / nskip));
    time = zeros(1, ceil(clockmax / nskip));

    interior = 2:(config.gridPoints - 1);
    count = 0;
    nextEvent = 1;

    for clock = 1:clockmax
        currentTime = clock * dt;

        while nextEvent <= nmax && events.tnote(nextEvent) <= currentTime
            amp = events.anote(nextEvent);
            pluckPos = events.pnote(nextEvent);
            if events.mnote(nextEvent) == 1
                [H, V] = apply_muted_rake(H, V, activeFret, config, amp, pluckPos);
            else
                stringIdx = guitar_to_index(events.inote(nextEvent));
                fret = events.fnote(nextEvent);
                [jleft, jactive] = get_active_segment(fret, config.length, config.dx, config.gridPoints);

                H(stringIdx, :) = 0;
                V(stringIdx, :) = 0;
                activeFret(stringIdx) = fret;
                [H(stringIdx, :), V(stringIdx, :)] = pluck_string( ...
                    H(stringIdx, :), V(stringIdx, :), jleft, jactive, amp, pluckPos);
            end

            nextEvent = nextEvent + 1;
        end

        for i = 1:config.nstrings
            if activeFret(i) >= 0
                [jleft, ~] = get_active_segment(activeFret(i), config.length, config.dx, config.gridPoints);
                H(i, 1:jleft) = 0;
                V(i, 1:jleft) = 0;
            else
                H(i, 1) = 0;
                V(i, 1) = 0;
            end

            V(i, interior) = V(i, interior) ...
                + (dt / config.dx^2) * (T(i) / config.mass(i)) * (H(i, interior + 1) - 2 * H(i, interior) + H(i, interior - 1)) ...
                + (dt / config.dx^2) * (R(i) / config.mass(i)) * (V(i, interior + 1) - 2 * V(i, interior) + V(i, interior - 1));

            H(i, interior) = H(i, interior) + dt * V(i, interior);
            H(i, 1) = 0;
            V(i, 1) = 0;
            H(i, config.gridPoints) = 0;
            V(i, config.gridPoints) = 0;

            if activeFret(i) >= 0
                [jleft, ~] = get_active_segment(activeFret(i), config.length, config.dx, config.gridPoints);
                H(i, 1:jleft) = 0;
                V(i, 1:jleft) = 0;
            end
        end

        if mod(clock, nskip) == 0
            count = count + 1;
            audio(count) = sum(H(:, config.gridPoints - 1));
            time(count) = currentTime;
        end
    end

    audio = audio(1:count);
    time = time(1:count);

    peak = max(abs(audio));
    if peak > 0
        audio = 0.95 * audio / peak;
    end
end


function validate_events(events, config)
    validPluck = (events.inote >= 1) & (events.inote <= config.nstrings) & (events.mnote == 0);
    validMute = (events.inote == 0) & (events.mnote == 1);
    if any(~(validPluck | validMute))
        error('Each event must be either a normal pluck (1..6) or a mute event (0).');
    end

    if any(events.fnote < 0) || any(events.fnote > config.maxFret)
        error('Fret numbers must be between 0 and maxFret.');
    end
end


function [jleft, jactive] = get_active_segment(fret, L, dx, J)
    if fret == 0
        jleft = 1;
        jactive = 2;
        return
    end

    xFret = L * (1 - 2^(-fret / 12));
    jleft = floor(1 + xFret / dx);
    jleft = max(1, min(J - 2, jleft));
    jactive = jleft + 1;
end


function [Hrow, Vrow] = pluck_string(Hrow, Vrow, jleft, jactive, amp, pluckPos)
    J = length(Hrow);
    jright = J;
    pluckPos = max(0.05, min(0.95, pluckPos));
    jpluck = round(jactive + pluckPos * (jright - jactive));
    jpluck = max(jactive, min(jright - 1, jpluck));

    Hrow(:) = 0;
    Vrow(:) = 0;

    for jj = jactive:jpluck
        Hrow(jj) = amp * (jj - jactive) / (jpluck - jactive + eps);
    end

    for jj = (jpluck + 1):(jright - 1)
        Hrow(jj) = amp * (jright - jj) / (jright - jpluck + eps);
    end

    Hrow(1:jleft) = 0;
    Vrow(1:jleft) = 0;
    Hrow(J) = 0;
    Vrow(J) = 0;
end


function [H, V] = apply_muted_rake(H, V, activeFret, config, amp, pluckPos)
% Render an "x" tab mark as a short muted rake on the top strings.

    H = 0.22 * H;
    V = 0.18 * V;

    rakeStrings = [2 1];
    for k = 1:length(rakeStrings)
        gstring = rakeStrings(k);
        idx = guitar_to_index(gstring);
        fret = max(activeFret(idx), 0);
        [jleft, jactive] = get_active_segment(fret, config.length, config.dx, config.gridPoints);
        [H(idx, :), V(idx, :)] = pluck_string(H(idx, :), V(idx, :), jleft, jactive, 0.55 * amp, pluckPos);
        H(idx, :) = 0.30 * H(idx, :);
        V(idx, :) = 0.20 * V(idx, :);
    end
end


function chord = make_chord(name, frets)
    if length(frets) ~= 6
        error('Chord %s must specify frets in [6 5 4 3 2 1] order.', name);
    end

    chord.name = name;
    chord.frets = frets(:).';
end


function section = make_pattern_section(name, tstart, chord, pattern, dtpluck, amp, ppluck)
    if length(pattern) ~= length(amp) || length(pattern) ~= length(ppluck)
        error('Section %s must provide one amp and pluckPos per event.', name);
    end

    section.name = name;
    section.kind = 'pattern';
    section.tstart = tstart;
    section.chord = chord;
    section.pattern = pattern(:).';
    section.dtpluck = dtpluck(:).';
    if length(section.dtpluck) == 1
        section.dtpluck = dtpluck * ones(size(section.pattern));
    elseif length(section.dtpluck) ~= length(section.pattern)
        error('Section %s must provide either one dtpluck or one per event.', name);
    end
    section.amp = amp(:).';
    section.ppluck = ppluck(:).';
end


function events = compile_song(song)
    events.tnote = [];
    events.anote = [];
    events.inote = [];
    events.fnote = [];
    events.pnote = [];
    events.mnote = [];

    for k = 1:length(song)
        section = song(k);

        switch section.kind
            case 'pattern'
                [t1, a1, i1, f1, p1, m1] = compile_pattern(section);
            otherwise
                error('Unknown section kind: %s', section.kind);
        end

        events.tnote = [events.tnote t1];
        events.anote = [events.anote a1];
        events.inote = [events.inote i1];
        events.fnote = [events.fnote f1];
        events.pnote = [events.pnote p1];
        events.mnote = [events.mnote m1];
    end

    [events.tnote, order] = sort(events.tnote);
    events.anote = events.anote(order);
    events.inote = events.inote(order);
    events.fnote = events.fnote(order);
    events.pnote = events.pnote(order);
    events.mnote = events.mnote(order);
end


function [tnote, anote, inote, fnote, pnote, mnote] = compile_pattern(section)
    np = length(section.pattern);

    tnote = zeros(1, np);
    anote = section.amp;
    inote = zeros(1, np);
    fnote = zeros(1, np);
    pnote = section.ppluck;
    mnote = zeros(1, np);

    for m = 1:np
        gstring = section.pattern(m);
        if gstring == 0
            inote(m) = 0;
            fnote(m) = 0;
            mnote(m) = 1;
        else
            fret = chord_fret(section.chord, gstring);

            if fret < 0
                error('Section "%s" uses muted string %d in the pattern.', section.name, gstring);
            end

            inote(m) = gstring;
            fnote(m) = fret;
        end

        if m == 1
            tnote(m) = section.tstart;
        else
            tnote(m) = tnote(m - 1) + section.dtpluck(m - 1);
        end
    end
end


function fret = chord_fret(chord, gstring)
    if gstring < 1 || gstring > 6
        error('Guitar string number must be between 1 and 6.');
    end

    fret = chord.frets(7 - gstring);
end


function idx = guitar_to_index(gstring)
    idx = 7 - gstring;
end

