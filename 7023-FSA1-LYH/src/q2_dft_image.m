function q2_dft_image()
%Q2_DFT_IMAGE  KQC7023 FSA1, Question 2.
%
%   2D discrete Fourier transform of an image: what the spectrum shows, where
%   the low-frequency energy sits, and what a high-pass filter does to the
%   picture.
%
%   Produces: fig/q2_*.png  and  out/q2_results.txt

root = fileparts(fileparts(mfilename('fullpath')));
figdir = fullfile(root,'fig'); outdir = fullfile(root,'out');
if ~exist(figdir,'dir'), mkdir(figdir); end
if ~exist(outdir,'dir'), mkdir(outdir); end

fid = fopen(fullfile(outdir,'q2_results.txt'),'w');
w = @(varargin) fprintf(fid, varargin{:});

%% ---------------------------------------------------------------- image
f = load_image(root);
[ny,nx] = size(f);
w('===== IMAGE =====\n');
w('size %d x %d, class double in [0,1], %d pixels\n', ny, nx, ny*nx);
w('mean %.4f, std %.4f, min %.4f, max %.4f\n\n', mean(f(:)), std(f(:)), min(f(:)), max(f(:)));

%% ------------------------------------------------------------ 2D DFT (a)
F  = fft2(f);              % unshifted
Fc = fftshift(F);          % DC moved to the centre
mag = abs(Fc);
logMag = log(1 + mag);

w('===== Q2(a)  2D DFT =====\n');
w('F(u,v) = sum_m sum_n f(m,n) exp(-j2pi(um/M + vn/N))\n');
w('DC coefficient F(0,0) = %+.2f  (= sum of all pixels * ... )\n', abs(Fc(ny/2+1, nx/2+1)));
w('mean of the image = %.6f, so |F(0,0)| = mean * M * N = %.2f\n\n', ...
    mean(f(:)), abs(Fc(ny/2+1, nx/2+1)));

%% ------------------------------------------------- low frequencies (b)
[Xg,Yg] = meshgrid(-nx/2:nx/2-1, -ny/2:ny/2-1);
R = hypot(Xg, Yg);                 % distance from the centre, in cycles/image
P = abs(Fc).^2;                    % power spectrum
Ptot = sum(P(:));

radii = [2 5 10 20 40 64 90];
w('===== Q2(b)  LOW-FREQUENCY CONCENTRATION =====\n');
w('  radius  %d-%d  |  share of total power  |  share of the spectrum area\n', ...
    1, 1);
w('  %6s %22s %26s\n','(pixels)','inside radius','inside radius');
for r = radii
    inside = R <= r;
    w('  %6d %21.2f %% %24.2f %%\n', r, 100*sum(P(inside))/Ptot, ...
        100*sum(inside(:))/numel(R));
end

% radial power profile (annulus means)
nb = 1:2:max(ny,nx)/2;
prof = zeros(numel(nb),1);
for k = 1:numel(nb)
    ring = (R >= nb(k)-0.5) & (R < nb(k)+0.5);
    if any(ring(:)), prof(k) = mean(P(ring)); end
end
% Where does the energy sit, ignoring the DC term?  DC alone is
% |F(0,0)|^2 = (mean*M*N)^2, which for this image is most of the power, so a
% statistic that includes it would say nothing about the structure.
Pdc = P(ny/2+1, nx/2+1);
w('DC term alone carries %.2f %% of the total power.\n', 100*Pdc/Ptot);
w('Excluding DC, the remaining energy is distributed as follows:\n');
ac = prof(2:end);  nbac = nb(2:end);
csum = cumsum(ac)/sum(ac);
r90  = nbac(find(csum >= 0.90, 1));
r50  = nbac(find(csum >= 0.50, 1));
rmean = sum(nbac(:).*ac)/sum(ac);
w('   mean radius %.1f px | 50 %% inside %d px | 90 %% inside %d px\n', rmean, r50, r90);
w('   (%d px is %.0f %% of the image half-width, i.e. structures longer than\n', ...
    r90, 100*r90/(nx/2));
w('    about %.0f px are described by these few low frequencies; everything\n', (nx/2)/max(r90,1));
w('    else is edge detail and noise.)\n\n');

%% ------------------------------------------------------ high-pass (c)
D0 = 30;
H_ideal = double(R > D0);                        % brick-wall high-pass
H_gauss = 1 - exp(-(R.^2)/(2*D0^2));             % Gaussian high-pass

g_ideal = real(ifft2(ifftshift(Fc .* H_ideal)));
g_gauss = real(ifft2(ifftshift(Fc .* H_gauss)));

w('===== Q2(c)  HIGH-PASS FILTERING =====\n');
w('cut-off D0 = %d pixels (%.3f cycles/pixel, spatial period %.1f px)\n', ...
    D0, D0/max(ny,nx), max(ny,nx)/D0);
w('%-18s %10s %10s %10s %10s\n','filter','min','max','std','mean');
w('%-18s %10.3f %10.3f %10.3f %10.3f\n','original   ', min(f(:)), max(f(:)), std(f(:)), mean(f(:)));
w('%-18s %10.3f %10.3f %10.3f %10.3f\n','ideal HP   ', min(g_ideal(:)), max(g_ideal(:)), std(g_ideal(:)), mean(g_ideal(:)));
w('%-18s %10.3f %10.3f %10.3f %10.3f\n','Gaussian HP', min(g_gauss(:)), max(g_gauss(:)), std(g_gauss(:)), mean(g_gauss(:)));

% how much of the variance each filter keeps
w('\nedge energy (std of the filtered image, normalised by the original):\n');
w('   ideal HP    : %.1f %%\n', 100*std(g_ideal(:))/std(f(:)));
w('   Gaussian HP : %.1f %%\n', 100*std(g_gauss(:))/std(f(:)));

% Quantitative ringing test, one dimension so that the image boundary cannot
% contaminate it: a clean step is filtered with the same two masks.
M = 512;
st = zeros(1, M);  st(M/2+1:end) = 1;
S  = fftshift(fft(st));
k  = -M/2:M/2-1;  rk = abs(k);
st_i = real(ifft(ifftshift(S .* double(rk > 20))));
st_g = real(ifft(ifftshift(S .* (1 - exp(-(rk.^2)/(2*20^2))))));
inner = 40:M-40;                      % ignore the wrap-around region
edge_pos = M/2 + 1;
far = inner(abs(inner - edge_pos) > 25);   % well away from the step
tail_i = 100*max(abs(st_i(far)));
tail_g = 100*max(abs(st_g(far)));
w('\nringing test on a clean step.  Both masks remove DC, so both produce a\n');
w('+-0.5 edge response; the difference is what is left away from the edge:\n');
w('   ideal HP    residual 25+ samples from the edge : %5.2f %% of the step\n', tail_i);
w('   Gaussian HP residual 25+ samples from the edge : %5.2f %%\n', tail_g);
w('   -> the brick-wall mask leaves a long sinc tail (Gibbs ringing) that\n');
w('      decays as 1/distance; the Gaussian mask has died out by then. That\n');
w('      is why the Gaussian response is preferred when the filtered image\n');
w('      is to be inspected visually.\n\n');

figure('Visible','off','Color','w','Position',[80 80 980 320]);
subplot(1,3,1); plot(inner, st(inner), 'k'); grid on; title('step edge'); ylim([-0.2 1.2]);
subplot(1,3,2); plot(inner, st_i(inner), 'Color',[0.85 0.33 0.10]); grid on;
title(sprintf('ideal HP: %.1f%% residual', tail_i)); ylim([-0.6 0.6]);
subplot(1,3,3); plot(inner, st_g(inner), 'Color',[0.15 0.55 0.30]); grid on;
title(sprintf('Gaussian HP: %.1f%%', tail_g)); ylim([-0.6 0.6]);
lightmode(gcf); exportgraphics(gcf, fullfile(figdir,'q2_ringing.png'),'Resolution',180); close(gcf);

fclose(fid);

%% ------------------------------------------------------------- figures
figure('Visible','off','Color','w','Position',[80 80 900 400]);
subplot(1,2,1); imshow(f,[]); title('(a) original image');
subplot(1,2,2); imshow(logMag,[]); title('(a) log magnitude of the shifted 2D DFT');
colormap(gca,parula); colorbar('off');
lightmode(gcf); exportgraphics(gcf, fullfile(figdir,'q2_spectrum.png'),'Resolution',180); close(gcf);

figure('Visible','off','Color','w','Position',[80 80 500 500]);
imshow(H_ideal, []); axis off;
set(gca, 'Position', [0.02 0.02 0.96 0.96]);
lightmode(gcf); exportgraphics(gcf, fullfile(figdir,'q2_mask.png'),'Resolution',180); close(gcf);

type(fullfile(outdir,'q2_results.txt'));
end

% ---------------------------------------------------------------- helpers
function f = load_image(root)
%LOAD_IMAGE  Use cameraman.tif when the Image Processing Toolbox is present,
%   otherwise build a synthetic image with the same kind of content.
cands = {'cameraman.tif', fullfile(root,'data','cameraman.tif')};
for k = 1:numel(cands)
    try
        img = imread(cands{k});
        f = double(img);
        if max(f(:)) > 1, f = f/255; end
        fprintf('using %s\n', cands{k});
        return
    catch
    end
end
% synthetic fallback: a bright square on a gradient, plus a fine grating
N = 256;
[xx,yy] = meshgrid(linspace(-1,1,N));
f = 0.5 + 0.3*xx + 0.2*yy;
f(abs(xx) < 0.3 & abs(yy) < 0.4) = 0.9;
f(abs(xx) < 0.15 & abs(yy) < 0.2) = 0.2;
f = f + 0.08*sin(2*pi*40*xx).*(abs(xx) < 0.5 & abs(yy) < 0.5);
f = mat2gray(f);
fprintf('cameraman.tif not found, using a synthetic test image\n');
end
