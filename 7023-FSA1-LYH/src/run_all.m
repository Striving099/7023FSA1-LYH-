function run_all()
%RUN_ALL  One command that reproduces every number and figure in the report.
%
%   Runs Question 1 (low-pass filter of the vibration signal) and Question 2
%   (2-D DFT of an image), writing:
%       out/q1_results.txt, out/q2_results.txt
%       fig/q1_*.png, fig/q2_*.png
%
%   Run:  run_all

root = fileparts(fileparts(mfilename('fullpath')));
cd(root);
addpath(genpath(fullfile(root,'src')));

fprintf('\n########## Question 1: low-pass filtering ##########\n');
q1_lowpass_filter;

fprintf('\n########## Question 2: 2-D DFT of an image ##########\n');
q2_dft_image;

fprintf('\nAll done.\n  numbers : out/q1_results.txt, out/q2_results.txt\n');
fprintf('  figures : fig/q1_*.png, fig/q2_*.png\n');
end
