function q1_lowpass_filter()
%Q1_LOWPASS_FILTER  KQC7023 FSA1, Question 1.
%
%   Industrial vibration monitoring: a 500 Hz vibration of interest is
%   contaminated by a 3000 Hz interference.  Design a digital low-pass
%   filter with a 1 kHz cut-off at fs = 10 kHz, apply it, and measure how
%   well the interference is removed while the vibration is preserved.
%
%   Produces: fig/q1_*.png  and  out/q1_results.txt

root = fileparts(fileparts(mfilename('fullpath')));
figdir = fullfile(root,'fig'); outdir = fullfile(root,'out');
if ~exist(figdir,'dir'), mkdir(figdir); end
if ~exist(outdir,'dir'), mkdir(outdir); end

fid = fopen(fullfile(outdir,'q1_results.txt'),'w');
log = @(varargin) fprintf(fid, varargin{:});

%% ---------------------------------------------------------------- signal
fs      = 10000;          % sampling frequency (given)
T       = 0.1;            % 0.1 s record = 1000 samples = 100 periods of 500 Hz
t       = (0:1/fs:T-1/fs).';
f_vib   = 500;            % desired vibration
f_int   = 3000;           % unwanted interference
A_vib   = 1.0;
A_int   = 0.5;            % interference at -6 dB relative to the vibration
x       = A_vib*sin(2*pi*f_vib*t) + A_int*sin(2*pi*f_int*t);

log('===== Q1(a)  SIGNAL =====\n');
log('fs = %d Hz, record %.3f s, %d samples\n', fs, T, numel(t));
log('desired  : %d Hz, amplitude %.2f\n', f_vib, A_vib);
log('unwanted : %d Hz, amplitude %.2f\n', f_int, A_int);
log('Nyquist  : %d Hz\n\n', fs/2);

[Px,f] = onesided_spectrum(x, fs);
log('peaks of the original spectrum:\n');
log('   %6.0f Hz : %7.4f  (amplitude)\n', f_vib, amp_at(Px,f,f_vib));
log('   %6.0f Hz : %7.4f  (amplitude)\n\n', f_int, amp_at(Px,f,f_int));

snr_in = 10*log10((A_vib^2/2)/(A_int^2/2));
log('SNR before filtering : %.2f dB\n\n', snr_in);

%% ------------------------------------------------------- filter design (b)
% FIR, equiripple (Parks-McClellan).  The transition band is placed between
% the vibration (500 Hz) and the interference (3000 Hz), centred on the
% 1 kHz cut-off required by the question.
pb = 800;  sb = 1200;     % passband and stopband edges around the 1 kHz cut-off
Ap = 0.5;  As = 60;       % passband ripple 0.5 dB, stopband attenuation 60 dB

lp = designfilt('lowpassfir', 'PassbandFrequency', pb, 'StopbandFrequency', sb, ...
                'PassbandRipple', Ap, 'StopbandAttenuation', As, 'SampleRate', fs);
N  = filtord(lp);
log('===== Q1(b)  FILTER DESIGN =====\n');
log('type            : FIR, equiripple (Parks-McClellan, firpm)\n');
log('passband edge   : %d Hz (ripple %.1f dB)\n', pb, Ap);
log('stopband edge   : %d Hz (attenuation %d dB)\n', sb, As);
log('cut-off         : 1000 Hz (geometric centre of the transition band)\n');
log('order           : %d  ->  %d taps\n', N, N+1);
log('group delay     : %.3f ms (N/2 samples = %d samples)\n\n', (N/2)/fs*1e3, N/2);

% order justification: Kaiser estimate for a windowed linear-phase FIR
dW = 2*pi*(sb-pb)/fs;
Nest = ceil((As-8)/(2.285*dW));
log('Kaiser order estimate for As=%d dB and a %d Hz transition: %d\n', As, sb-pb, Nest);
log('actual equiripple order %d is in the same range (equiripple is more efficient).\n\n', N);

% order sweep: how much attenuation at 3 kHz for shorter filters?
log('design trade-off: target attenuation vs the order it costs\n');
log('   %10s %8s %8s %16s\n','As target','order','taps','|H| at 3000 Hz');
for AsTry = [40 50 60 70 80]
    dTry = designfilt('lowpassfir','PassbandFrequency',pb,'StopbandFrequency',sb, ...
                      'PassbandRipple',Ap,'StopbandAttenuation',AsTry,'SampleRate',fs);
    hTry = freqz(dTry, [f_int f_int], fs);
    log('   %8d dB %8d %8d %13.1f dB\n', AsTry, filtord(dTry), ...
        numel(dTry.Coefficients), 20*log10(abs(hTry(1))));
end
log('\n');

% IIR alternative, for the justification discussion
[bi,ai] = butter(6, 1000/(fs/2));
log('IIR alternative: Butterworth order 6, cut-off 1 kHz\n');
log('   |H| at 500 Hz  : %7.3f dB\n', local_db_ba(bi,ai,f_vib,fs));
log('   |H| at 3000 Hz : %7.1f dB\n', local_db_ba(bi,ai,f_int,fs));
log('   (IIR is shorter but non-linear phase; the FIR keeps the waveform shape.)\n\n');

%% ------------------------------------------------------- filtering (c)
y = filter(lp, x);                 % causal implementation
y_zp = filtfilt(lp, x);            % zero-phase version, for the report

[Py,fy] = onesided_spectrum(y, fs);

% Amplitudes are measured with a least-squares sine fit on the steady-state
% part of the record, so the start-up transient of the filter cannot bias the
% reading (an FFT over the whole record would under-read by about 3 %).
ss = (N+1):numel(t) - N;
a500_in  = fit_amp(x, t, ss, f_vib);
a3000_in = fit_amp(x, t, ss, f_int);
a500_out  = fit_amp(y, t, ss, f_vib);
a3000_out = fit_amp(y, t, ss, f_int);

log('===== Q1(c)  FILTERED SIGNAL (steady-state amplitudes) =====\n');
log('   %6.0f Hz :  %7.4f  ->  %7.4f\n', f_vib, a500_in,  a500_out);
log('   %6.0f Hz :  %7.4f  ->  %7.4f\n\n', f_int, a3000_in, a3000_out);

%% -------------------------------------------------------- metrics (d)
g500  = a500_out  / a500_in;
g3000 = a3000_out / a3000_in;
snr_out = 20*log10(g500/g3000) + snr_in;
log('===== Q1(d)  PERFORMANCE =====\n');
log('gain at   500 Hz : %8.4f  (%+6.3f dB)\n', g500, 20*log10(g500));
log('gain at  3000 Hz : %8.6f  (%+7.1f dB)\n', g3000, 20*log10(g3000));
log('SNR after filtering : %.2f dB  (improvement %.2f dB)\n', snr_out, snr_out-snr_in);
log('THD before : %.1f %%   after : %.2f %%\n', ...
    100*a3000_in/a500_in, 100*a3000_out/a500_out);
log('maximum error between the filtered signal and the pure 500 Hz component\n');
log('(steady state only: the first and last %d samples are skipped)\n', N);
pure = A_vib*sin(2*pi*f_vib*t);
D = round(N/2);
aligned = y(D+1:end) - pure(1:end-D);
aligned = aligned(N+1:end-N);
log('   causal, delay removed : %.4f  (filter delay = %d samples = %.2f ms)\n', ...
    max(abs(aligned)), D, D/fs*1e3);
zp = y_zp(N+1:end-N) - pure(N+1:end-N);
log('   zero-phase (filtfilt) : %.4f\n', max(abs(zp)));
log('   (the residual is the %.2f dB passband ripple plus the interference)\n', ...
    -20*log10(g500));

fclose(fid);

%% ------------------------------------------------------------- figures
figure('Visible','off','Color','w','Position',[80 80 1000 360]);
plot(t*1e3, x, 'Color',[0.15 0.35 0.65]); grid on;
xlabel('time (ms)'); ylabel('amplitude');
title('(a) Generated signal: 500 Hz vibration + 3000 Hz interference');
lightmode(gcf); exportgraphics(gcf, fullfile(figdir,'q1_signal_time.png'),'Resolution',180); close(gcf);

figure('Visible','off','Color','w','Position',[80 80 1000 360]);
stem(f(1:80), Px(1:80), 'filled', 'MarkerSize',3); grid on;
xlabel('frequency (Hz)'); ylabel('amplitude');
title('(a) Single-sided amplitude spectrum of the original signal');
xlim([0 800]); lightmode(gcf);
exportgraphics(gcf, fullfile(figdir,'q1_signal_spectrum.png'),'Resolution',180); close(gcf);

figure('Visible','off','Color','w','Position',[80 80 980 380]);
[H,fh] = freqz(lp, 4096, fs);
plot(fh, 20*log10(abs(H)), 'LineWidth',1.6); hold on;
yline(-60,'k--'); xline(1000,'k:');
plot([0 fs/2], [0 0], 'k:'); grid on;
xlabel('frequency (Hz)'); ylabel('magnitude (dB)');
ylim([-100 5]); xlim([0 5000]);
title(sprintf('(b) Frequency response of the %d-tap FIR low-pass filter', N+1));
lightmode(gcf); exportgraphics(gcf, fullfile(figdir,'q1_filter_response.png'),'Resolution',180); close(gcf);

figure('Visible','off','Color','w','Position',[80 80 1000 480]);
subplot(2,1,1);
plot(t*1e3, x, 'Color',[0.55 0.55 0.55]); hold on;
plot(t*1e3, y, 'Color',[0.85 0.33 0.10], 'LineWidth',1.1);
grid on; ylabel('amplitude');
legend({'original','filtered'},'Location','northeast');
title('(c) Time domain: original vs filtered');
subplot(2,1,2);
stem(f(1:80), Py(1:80), 'filled', 'MarkerSize',3); hold on;
stem(f(1:80), Px(1:80), 'MarkerSize',3);
grid on; xlabel('frequency (Hz)'); ylabel('amplitude');
xlim([0 800]);
legend({'filtered','original'},'Location','northeast');
title('(c) Amplitude spectrum after filtering');
lightmode(gcf); exportgraphics(gcf, fullfile(figdir,'q1_compare.png'),'Resolution',180); close(gcf);

figure('Visible','off','Color','w','Position',[80 80 1000 400]);
ax1 = subplot(2,1,1);
plot(t*1e3, x, 'Color',[0.55 0.55 0.55]); grid on; ylabel('amplitude');
title('Original: interference dominates the peaks of the vibration');
ax2 = subplot(2,1,2);
plot(t*1e3, y_zp, 'Color',[0.10 0.45 0.20], 'LineWidth',1.2); hold on;
plot(t*1e3, pure, 'k--', 'LineWidth',1.0);
grid on; xlabel('time (ms)'); ylabel('amplitude');
legend({'zero-phase filtered','pure 500 Hz'},'Location','northeast');
title('After filtering: the 500 Hz vibration is recovered');
lightmode(gcf); exportgraphics(gcf, fullfile(figdir,'q1_recovery.png'),'Resolution',180); close(gcf);

type(fullfile(outdir,'q1_results.txt'));
end

% ---------------------------------------------------------------- helpers
function [P,f] = onesided_spectrum(x, fs)
N = numel(x);
X = fft(x);
P = 2*abs(X)/N;
P = P(1:floor(N/2)+1);
f = (0:floor(N/2)).' * fs / N;
end

function a = amp_at(P, f, fc)
[~,i] = min(abs(f - fc));
a = P(i);
end

function g = local_db(d, fc, fs)
h = freqz(d, [fc fc], fs);
g = 20*log10(max(abs(h(1)),1e-12));
end

function g = local_db_ba(b, a, fc, fs)
h = freqz(b, a, [fc fc], fs);
g = 20*log10(max(abs(h(1)),1e-12));
end

function a = fit_amp(y, t, idx, fc)
%FIT_AMP  Amplitude of the sinusoid at fc, by least squares on y(idx).
tt = t(idx); yy = y(idx);
M = [sin(2*pi*fc*tt) cos(2*pi*fc*tt)];
c = M \ yy;
a = hypot(c(1), c(2));
end
