function probe_comm_acpr()
% Deterministic synthetic-signal probe for comm.ACPR (zero proprietary waveform data).
% Keep phase convention and probe_revision in sync with match_probe_python.py.

Fs = 368.64e6;
BW = 4.5e6;

cases = {
    struct('name', 'case1_dual_3tone',      'N', 36952, 'MF', -35.0e6, 'AF', [15.0e6, 55.0e6],  'mode', 1), ...
    struct('name', 'case2_dual_broadband',  'N', 36952, 'MF', -35.0e6, 'AF', [15.0e6, 55.0e6],  'mode', 2), ...
    struct('name', 'case3_multi_broadband', 'N', 44207, 'MF', -17.5e6, 'AF', [-35.0e6, 70.0e6], 'mode', 3), ...
    struct('name', 'case4_multi_bandedge',  'N', 44207, 'MF', -17.5e6, 'AF', [-35.0e6, 70.0e6], 'mode', 4)
};

out = struct();
out.probe_revision = 2;
out.matlab_version = version;
out.matlab_release = version('-release');

% Capture default comm.ACPR object properties
h0 = comm.ACPR('SampleRate', Fs, 'MainChannelFrequency', -35e6, ...
    'MainMeasurementBandwidth', BW, 'AdjacentChannelOffset', [15e6, 55e6], ...
    'AdjacentMeasurementBandwidth', BW, ...
    'MainChannelPowerOutputPort', true, 'AdjacentChannelPowerOutputPort', true);
props = struct();
pnames = properties(h0);
for i = 1:numel(pnames)
    k = pnames{i};
    try
        val = h0.(k);
        jsonencode(val);
        props.(k) = val;
    catch
        props.(k) = 'NON_JSON';
    end
end
release(h0);
out.comm_acpr_properties = props;

results = cell(numel(cases), 1);
for c = 1:numel(cases)
    cfg = cases{c};
    x = build_synthetic_signal(cfg.N, Fs, cfg.MF, cfg.AF, BW, cfg.mode);
    [acpr_dbc, main_dbm, adj_dbm] = ACPR_Calc(x, Fs, cfg.MF, cfg.AF, BW, BW);
    if cfg.mode == 1
        % Allow for finite-record leakage at the two non-bin-centred tones.
        assert(max(abs(acpr_dbc(:) - [-30; -40])) < 0.01, ...
            'Three-tone reference powers differ from the expected -30/-40 dBc.');
    end
    [acpr_scaled, main_scaled, adj_scaled] = ACPR_Calc(x * 10000.0, Fs, cfg.MF, cfg.AF, BW, BW);

    r = struct();
    r.name = cfg.name;
    r.N = cfg.N;
    r.MF = cfg.MF;
    r.AF = cfg.AF;
    r.BW = BW;
    r.signal_checksum_re = sum(real(x));
    r.signal_checksum_im = sum(imag(x));
    r.signal_energy = sum(abs(x).^2);
    r.acpr_dbc = acpr_dbc(:).';
    r.main_dbm = main_dbm;
    r.adj_dbm = adj_dbm(:).';
    r.scale10000_acpr_diff = max(abs(acpr_scaled(:) - acpr_dbc(:)));
    r.scale10000_main_shift = main_scaled - main_dbm;
    results{c} = r;

    fprintf('%s | energy=%.12f | main=%.12f dBm | adj=[%.12f, %.12f] dBm | ACPR=[%.12f, %.12f] dBc\n', ...
        cfg.name, r.signal_energy, r.main_dbm, r.adj_dbm(1), r.adj_dbm(2), r.acpr_dbc(1), r.acpr_dbc(2));
end
out.cases = results;

txt = jsonencode(out, 'PrettyPrint', true);
fid = fopen('probe_output.json', 'w');
fwrite(fid, txt, 'char');
fclose(fid);

fprintf('=== BEGIN_PROBE_JSON ===\n%s\n=== END_PROBE_JSON ===\n', txt);
end

function x = build_synthetic_signal(N, Fs, MF, AF, BW, mode)
n = (0:(N-1)).';
t = n / Fs;
if mode == 1
    % Offsets in radians change phase only. Tone powers are -30 and -40 dBc.
    x = exp(1j * 2 * pi * MF * t) ...
      + sqrt(1e-3) * exp(1j * (2 * pi * (MF + AF(1)) * t + 0.3)) ...
      + sqrt(1e-4) * exp(1j * (2 * pi * (MF + AF(2)) * t - 0.7));
elseif mode == 2 || mode == 3
    % Dense deterministic multi-tone across main + adjacent windows + out-of-band floor
    x = zeros(N, 1);
    for k = -40:40
        fk = MF + (k / 40.0) * (BW * 0.55);
        ph = 0.71 * k + 0.13 * (k^2);
        amp = 1.0 / sqrt(81.0) * (1.0 + 0.15 * cos(0.5 * k));
        x = x + amp * exp(1j * (2 * pi * fk * t + ph));
    end
    for a = 1:numel(AF)
        fc = MF + AF(a);
        scale = 0.025 * a;
        for k = -25:25
            fk = fc + (k / 25.0) * (BW * 0.60);
            ph = -0.43 * k + 0.09 * (k^2) + a;
            x = x + (scale / sqrt(51.0)) * exp(1j * (2 * pi * fk * t + ph));
        end
    end
else
    % Band-edge stress signal: strong tones placed right around MF +- BW/2 and (MF+AF) +- BW/2
    df = Fs / 65536.0; % 5625 Hz
    x = exp(1j * 2 * pi * MF * t);
    offsets_edge = [-2*df, -0.6*df, -0.15*df, 0.0, 0.15*df, 0.6*df, 2*df];
    for m = 1:numel(offsets_edge)
        % Near upper/lower edges of adjacent channel 1
        f_lo = (MF + AF(1) - BW/2) + offsets_edge(m);
        f_hi = (MF + AF(1) + BW/2) + offsets_edge(m);
        x = x + 0.04 * exp(1j * (2 * pi * f_lo * t + 0.31 * m)) ...
              + 0.03 * exp(1j * (2 * pi * f_hi * t - 0.57 * m));
    end
    x = x + 0.01 * exp(1j * 2 * pi * (MF + AF(2)) * t);
end
end
