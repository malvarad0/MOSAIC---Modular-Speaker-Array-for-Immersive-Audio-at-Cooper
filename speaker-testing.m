% Speaker Testing 
% ME394: Senior Design
% Last Updated: 04/29/26 

clc; clear all; close all;

%% Initialize DAQ
daq.reset;
daq_variable = daq("ni");

fs = 44100; % Hz
daq_variable.Rate = fs;

input = addinput(daq_variable, "Dev2", "ai0", "IEPE");
output = addoutput(daq_variable, "Dev2", "ao0", "Voltage");

% User Volume Control (0 to 1 recommended)
volume = 1;   % <--- CHANGE THIS VALUE TO CONTROL OUTPUT LEVEL

% Parameters
T = 1;  % total duration
Tp = 0.5; % sweep duration
N = fs*T;
Np = fs*Tp;
dt = 1/fs;

t = (0:N-1).'*dt;
tp = (0:Np-1).'*dt;

%% Generate Sweep
f1 = 20;
f2 = 20000;

phi = (2*pi*f1*Tp / log(f2/f1)) * ((f2/f1).^(tp/Tp) - 1);
x_sweep = sin(phi);
x_trial = [x_sweep; zeros(N - Np, 1)];

N_trials = 5;
out_signal = repmat(x_trial, N_trials, 1);

% Normalize and Apply Volume
out_signal = out_signal ./ max(abs(out_signal)) * 3.5;  % full-scale
out_signal = out_signal * volume;                       % apply volume control

%% White noise signal
fs = 44100;
T = 20;
Tp = 0.5;

N = fs*T;
Np = fs*Tp;

dt = 1/fs;
t = (0:N-1).'*dt;

df = 1/T;
f = (0:N-1).'*df;

tp = (0:Np-1).'*dt;

x_white = generate_noise(fs, T, 0); % case 0 for white noise
x_trial = [x_white; zeros(N - Np, 1); 2*x_white; zeros(N - Np, 1); 3*x_white; zeros(N - Np, 1); 4*x_white; zeros(N - Np, 1);];

N_trials = 1;
out_signal = repmat(x_trial, N_trials, 1);
%out_signal = [x_trial 2*x_trial, 3*x_trial, 4*x_trial];
out_signal = out_signal ./ max(abs(out_signal)) * 3.5;  % full-scale

figure;
plot(out_signal);

% OUTPUT SIGNAL SHOULD BE DIFFERENT RANDOM NOISE SIGNALS + MAKE SIGNAL
% DURATION LONGER - 20s

%% Run Test
N_angles = 1; % # of tests based on increments
V = zeros(length(out_signal), N_angles);

for ii = 1:N_angles

    disp('Starting test, leave room...');
    pause(1);
    disp('Running...');

    V(:,ii) = readwrite(daq_variable, out_signal, "OutputFormat", "Matrix");

    t_tot = (0:length(out_signal)-1).'*dt;

    figure(1)
    plot(t_tot, V(:,ii));
    title(['Recorded Signal, Angle ' num2str(ii)])

    % Impulse Response
    V_temp = reshape(V(:,ii), N, N_trials);
    V_FFT = FFT(V_temp, dt);
    V_FFT = mean(V_FFT, 2);

    X_FFT = FFT(x_trial, dt);
    H = V_FFT ./ X_FFT;
    h = IFFT(H, dt);

    figure(2)
    plot(t, h);
    title(['Impulse Response, Angle ' num2str(ii)])

    disp('Done.')
    pause;
end

%% look at data
t_tot = (0:length(out_signal)-1).'*dt;

figure(1)
plot(t_tot,V);
legend;

%% Save Data
writematrix(V,'267cm.csv');
audiowrite(V, 'MeshTest1.wav');

%% FUNCTIONS
% Maria Alvarado
% EID465, HW 1
% Problem 1, Part B
% IFFT
function x = IFFT(X, dt)    % output = functionName(arg1, arg2, ...)     FastFourierTransform = ;
    N = length(X);
    X_shifted = circshift(X, -ceil(N/2-1), 1);
    x = ifft(X_shifted)/dt;
end
% Maria Alvarado
% EID465, HW 1
% Problem 1, Part A
% FFT
function [X, f] = FFT(x, dt) 
    N = length(x);
    X_unshifted = fft(x)*dt;
    X = circshift(X_unshifted, ceil(N/2-1), 1);
    f = (-N/2 +1: N/2).'/(dt*N); % Compute the frequency vector for the FFT output
end

%% Noise Function
function noise = generate_noise(fs, T, type)

N = round(T*fs);  % Total number of samples
dt = 1/fs;

switch type
    case 0  % White noise
        noise = randn(N, 1);

    case 1  % Pink noise (1/f)
        % Generate white noise
        X = randn(N, 1);
        % FFT
        Xf = FFT(X, dt);
        % Frequency vector
        freqs = (1:N)';
        % Avoid division by zero
        freqs(1) = 1;
        % Apply 1/sqrt(f) filter
        Xf = Xf./sqrt(freqs);
        % IFFT to time domain
        noise = real(IFFT(Xf, dt));
        %noise = IFFT(Xf, dt);
        noise = noise(:);

    case -1  % Brown noise (1/f^2)
        % Generate white noise
        X = randn(N, 1);
        % FFT
        Xf = FFT(X, dt);
        % Frequency vector
        freqs = (1:N)';
        % Avoid division by zero
        freqs(1) = 1;
        % Apply 1/f filter
        Xf = Xf ./ freqs;
        % IFFT to time domain
        noise = real(IFFT(Xf, dt));
        noise = noise(:);

    otherwise
        error('Invalid noise type. Use 0 (white), 1 (pink), or -1 (brown).');
end

% Normalize to prevent clipping
noise = noise - mean(noise);
noise = noise / max(abs(noise));
end