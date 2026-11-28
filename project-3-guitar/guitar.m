% guitar.m
% Finite-difference skeleton for a plucked 6-string guitar.
% Based on the vibrating-string model in Peskin's "Computer Simulation of
% Stringed Instruments", adapted from piano-style striking to guitar-style
% fretting and plucking.

clear all
close all
clc

% -------------------------------------------------------------------------
% Song structure
%
% We use standard guitar string numbering in the musical description:
%   6 = low E2, 5 = A2, 4 = D3, 3 = G3, 2 = B3, 1 = high E4
%
% A chord stores frets in the conventional order [6 5 4 3 2 1].
% Use -1 for a muted string.
%
% Each section of the song can later become:
%   - one chord with an arpeggio pattern
%   - one chord plus a melody
%   - a short phrase in a larger arrangement
% -------------------------------------------------------------------------

Cmaj = make_chord('C', [-1 3 2 0 1 0]);

song(1) = make_arpeggio_section( ...
    'C arpeggio 53231323', ...
    0.00, ...
    Cmaj, ...
    [5 3 2 3 1 3 2 3], ...
    0.22, ...
    0.90, ...
    0.18);

[tnote, anote, inote, fnote, pnote] = compile_song(song);

nmax = length(tnote);
if any([length(anote), length(inote), length(fnote), length(pnote)] ~= nmax)
    error('tnote, anote, inote, fnote, and pnote must have the same length.');
end

% -------------------------------------------------------------------------
% Guitar/string parameters
% -------------------------------------------------------------------------
nstrings = 6;
if any(inote < 1) || any(inote > nstrings)
    error('Each entry of inote must be an integer between 1 and 6.');
end
if any(fnote < 0)
    error('Fret numbers must be nonnegative.');
end

L = 0.65;              % physical string length (m), approx. classical guitar
J = 161;               % grid points per string
dx = L/(J-1);          % space step
maxFret = 18;          % used for a simple safety check
if any(fnote > maxFret)
    error('A fret number exceeds maxFret. Increase maxFret if needed.');
end

% Standard tuning frequencies (Hz) stored by array index:
%   index 1..6 corresponds to guitar strings 6..1
fopen = [82.41 110.00 146.83 196.00 246.94 329.63];

% Per-string parameters. These are intentionally simple first guesses.
M = [1 1 1 1 1 1];     % mass per unit length
tau = [4.0 3.6 3.2 2.8 2.4 2.0];  % rough decay times (s)

T = zeros(1,nstrings);
R = zeros(1,nstrings);
dtmax = zeros(1,nstrings);

for i = 1:nstrings
    T(i) = M(i)*(2*L*fopen(i))^2;
    R(i) = (2*M(i)*L^2)/(tau(i)*pi^2);
    dtmax(i) = -R(i)/T(i) + sqrt((R(i)/T(i))^2 + dx^2/(T(i)/M(i)));
end

dtmaxmin = min(dtmax);
nskip = ceil(1/(8192*dtmaxmin));
dt = 1/(8192*nskip);   % audio sample spacing after decimation is 1/8192 s

tmax = tnote(nmax) + 4.0;
clockmax = ceil(tmax/dt);

% -------------------------------------------------------------------------
% State variables
% H = displacement, V = velocity
% -------------------------------------------------------------------------
H = zeros(nstrings,J);
V = zeros(nstrings,J);

% Which fret is currently held on each string.
% -1 means "no active note currently ringing on this string".
activeFret = -ones(nstrings,1);

% Sound recording arrays
count = 0;
S = zeros(1,ceil(clockmax/nskip));
tsave = zeros(1,ceil(clockmax/nskip));

% Interior indices for the full grid
j = 2:(J-1);
n = 1;

for clock = 1:clockmax
    t = clock*dt;

    % Start every note whose onset time has arrived.
    while ((n <= nmax) && (tnote(n) <= t))
        istring = guitar_to_index(inote(n));
        ifret = fnote(n);
        apluck = anote(n);
        ppluck = pnote(n);

        [jleft, jactive] = get_active_segment(ifret, L, dx, J);

        % On a real guitar, starting a new note on the same string replaces
        % the old one, so we reset that string before applying the new pluck.
        H(istring,:) = 0;
        V(istring,:) = 0;
        activeFret(istring) = ifret;

        [H(istring,:), V(istring,:)] = pluck_string( ...
            H(istring,:), V(istring,:), jleft, jactive, apluck, ppluck);

        n = n + 1;
    end

    % Advance all strings by one time step.
    for i = 1:nstrings
        if activeFret(i) >= 0
            [jleft, ~] = get_active_segment(activeFret(i), L, dx, J);

            % Enforce the fret as an internal fixed boundary:
            % all points from the nut side up to the fret are clamped.
            if jleft > 1
                H(i,1:jleft) = 0;
                V(i,1:jleft) = 0;
            else
                H(i,1) = 0;
                V(i,1) = 0;
            end
        end

        V(i,j) = V(i,j) ...
            + (dt/dx^2)*(T(i)/M(i))*(H(i,j+1) - 2*H(i,j) + H(i,j-1)) ...
            + (dt/dx^2)*(R(i)/M(i))*(V(i,j+1) - 2*V(i,j) + V(i,j-1));

        H(i,j) = H(i,j) + dt*V(i,j);

        % Keep both endpoints fixed. If a fret is active, keep the fret side fixed too.
        H(i,1) = 0;
        V(i,1) = 0;
        H(i,J) = 0;
        V(i,J) = 0;

        if activeFret(i) >= 0
            [jleft, ~] = get_active_segment(activeFret(i), L, dx, J);
            if jleft > 1
                H(i,1:jleft) = 0;
                V(i,1:jleft) = 0;
            end
        end
    end

    if mod(clock,nskip) == 0
        count = count + 1;
        % Sample near the bridge instead of summing at the fixed endpoint.
        S(count) = sum(H(:,J-1));
        tsave(count) = t;
    end
end

soundsc(S(1:count),8192)

figure(1)
plot(tsave(1:count),S(1:count),'k-')
xlabel('time (s)')
ylabel('sound sample')
title('Simulated guitar waveform')
grid on


function [jleft, jactive] = get_active_segment(ifret, L, dx, J)
% Returns:
%   jleft   = last grid point on the nut side that is clamped to zero
%   jactive = first grid point that belongs to the vibrating segment

    if ifret == 0
        jleft = 1;
        jactive = 2;
        return
    end

    x_fret = L*(1 - 2^(-ifret/12));
    jleft = floor(1 + x_fret/dx);
    jleft = max(1,min(J-2,jleft));
    jactive = jleft + 1;
end


function [Hrow, Vrow] = pluck_string(Hrow, Vrow, jleft, jactive, apluck, ppluck)
% Applies a triangular pluck displacement on the vibrating portion only.

    J = length(Hrow);
    jright = J;

    ppluck = max(0.05,min(0.95,ppluck));
    jpluck = round(jactive + ppluck*(jright - jactive));
    jpluck = max(jactive,min(jright-1,jpluck));

    Hrow(:) = 0;
    Vrow(:) = 0;

    for jj = jactive:jpluck
        Hrow(jj) = apluck*(jj - jactive)/(jpluck - jactive + eps);
    end

    for jj = (jpluck+1):(jright-1)
        Hrow(jj) = apluck*(jright - jj)/(jright - jpluck + eps);
    end

    if jleft >= 1
        Hrow(1:jleft) = 0;
        Vrow(1:jleft) = 0;
    end

    Hrow(J) = 0;
    Vrow(J) = 0;
end


function chord = make_chord(name, frets)
% frets are given in standard guitar order [6 5 4 3 2 1]

    if length(frets) ~= 6
        error('Chord %s must specify 6 fret values in order [6 5 4 3 2 1].', name);
    end

    chord.name = name;
    chord.frets = frets(:).';
end


function section = make_arpeggio_section(name, tstart, chord, pattern, dtpluck, amp, ppluck)
% pattern lists guitar string numbers, e.g. [5 3 2 3 1 3 2 3]

    section.name = name;
    section.kind = 'arpeggio';
    section.tstart = tstart;
    section.chord = chord;
    section.pattern = pattern(:).';
    section.dtpluck = dtpluck;
    section.amp = amp;
    section.ppluck = ppluck;
end


function [tnote, anote, inote, fnote, pnote] = compile_song(song)
% Converts a list of sections into flat note-event arrays used by the solver.

    tnote = [];
    anote = [];
    inote = [];
    fnote = [];
    pnote = [];

    for k = 1:length(song)
        section = song(k);

        switch section.kind
            case 'arpeggio'
                [t1, a1, i1, f1, p1] = compile_arpeggio(section);
            otherwise
                error('Unknown section kind: %s', section.kind);
        end

        tnote = [tnote t1];
        anote = [anote a1];
        inote = [inote i1];
        fnote = [fnote f1];
        pnote = [pnote p1];
    end

    [tnote, order] = sort(tnote);
    anote = anote(order);
    inote = inote(order);
    fnote = fnote(order);
    pnote = pnote(order);
end


function [tnote, anote, inote, fnote, pnote] = compile_arpeggio(section)
    np = length(section.pattern);

    tnote = zeros(1,np);
    anote = section.amp*ones(1,np);
    inote = zeros(1,np);
    fnote = zeros(1,np);
    pnote = section.ppluck*ones(1,np);

    for m = 1:np
        gstring = section.pattern(m);
        fret = chord_fret(section.chord, gstring);

        if fret < 0
            error('Section "%s" asks for muted string %d in the picking pattern.', ...
                section.name, gstring);
        end

        tnote(m) = section.tstart + (m-1)*section.dtpluck;
        inote(m) = gstring;
        fnote(m) = fret;
    end
end


function fret = chord_fret(chord, gstring)
% gstring is the conventional guitar string number 6..1

    if (gstring < 1) || (gstring > 6)
        error('Guitar string number must be between 1 and 6.');
    end

    fret = chord.frets(7 - gstring);
end


function idx = guitar_to_index(gstring)
% Maps conventional guitar string numbers to solver row indices.
%   string 6 -> index 1
%   string 1 -> index 6

    idx = 7 - gstring;
end

