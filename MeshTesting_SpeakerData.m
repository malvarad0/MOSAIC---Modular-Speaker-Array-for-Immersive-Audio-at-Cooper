% Maria Alvarado
% 04-28-26
% Data for Speaker-Mesh Test

clc; close all; clear all;

% Setup Data 
V1 = readmatrix('MeshTest1_.25_042826.csv');
V2 = readmatrix('MeshTest2_.5_042826.csv');
V3 = readmatrix('MeshTest3_.75_042826.csv');
V4 = readmatrix('MeshTest4_1.00_042826.csv');

% V1 = readmatrix('0.125_042926.csv');
% V2 = readmatrix('0.25_042926.csv');
% V3 = readmatrix('0.5_042926.csv');
% V4 = readmatrix('0.75_042926.csv');
% V5 = readmatrix('1_042926.csv');

%Combine the data from all matrices into a single variable for processing
V = [V1, V2, V3, V4];

fs = 44100;
N_tot = length(V);
t_tot = (0:N_tot-1)/fs;

T = 1; 
Tp = 0.5;
N = fs*T;
Np = fs*Tp;

dt = 1/fs;
t = (0:N-1).'*dt;

df = 1/T;
f = (0:N-1).'*df;

tp = (0:Np-1).'*dt;

%% Sine Sweep Signal
f1 = 20;
f2 = 20000;
% phi = 2*pi*(f2-f1)/(2*Tp)*tp.^2+f1*tp; % linear
phi = (2*pi*f1*Tp / log(f2/f1)) * ((f2/f1).^(tp/Tp) - 1);
x_sweep = sin(phi);
x_trial = [x_sweep; zeros(N - Np, 1)];

N_trials = 20;
out_signal = repmat(x_trial, N_trials, 1);
out_signal = out_signal./max(abs(out_signal))*3.5;

%% White noise signal
fs = 44100;
T = 1;
Tp = 0.5;

N = fs*T;
Np = fs*Tp;

dt = 1/fs;
t = (0:N-1).'*dt;

df = 1/T;
f = (0:N-1).'*df;

tp = (0:Np-1).'*dt;

x_white = generate_noise(fs, T, 0); % case 0 for white noise
%x_trial = [x_white; zeros(N - Np, 1); 2*x_white; zeros(N - Np, 1); 3*x_white; zeros(N - Np, 1); 4*x_white; zeros(N - Np, 1);];
x_trial = [x_white; zeros(N - Np, 1)];

N_trials = 5;
out_signal = repmat(x_trial, N_trials, 1);
%out_signal = [x_trial 2*x_trial, 3*x_trial, 4*x_trial];
out_signal = out_signal ./ max(abs(out_signal)) * 3.5;  % full-scale

figure;
plot(out_signal);

% OUTPUT SIGNAL SHOULD BE DIFFERENT RANDOM NOISE SIGNALS + MAKE SIGNAL
% DURATION LONGER - 20s


%% Calculate the Impulse and Frequency Response
N_angles = 4;
h = zeros(N,N_angles);

for ii = 1:N_angles
    V_temp = reshape(V(:,ii), [], N_trials);
    [V_FFT, f] = FFT(V_temp, dt);
    V_FFT = mean(V_FFT, 2);
    
    X_FFT = FFT(x_trial, dt);
    H(:,ii) = V_FFT./X_FFT;
    h = IFFT(H,dt);

end

%%
figure;
plot(t_tot, V);
xlabel('Time [s]');
ylabel('Voltage [V]');
title('Interrupted Noise Test 1')

figure;
semilogx(f, 20*log10(abs(V_FFT)));



%% Plotting
figure(1);
plot(t_tot, V);
title('Voltage vs Time');
xlabel('Time [s]')
ylabel('Voltage [V]')
legend('0.25 Volume', '0.50 Volume', '0.75 Volume', '1.00 Volume');
grid on;

% impulse response
figure(2);
plot(t, h);
xlabel('Time [s]')
xlim([0 0.02]);
ylabel('Amplitude [WU]')
title('Impulse Response')
legend('0.25 Volume', '0.50 Volume', '0.75 Volume', '1.00 Volume');
grid on;

% frequency response
figure(3);
semilogx(f, 20*log(abs(H)));
xlabel('Frequency [Hz]');
ylabel('Amplitude [dB]');
ylim([-200 0]); %RS75
title('Frequency Response')
legend('0.25 Volume', '0.50 Volume', '0.75 Volume', '1.00 Volume');
grid on;

% normalized frequency response
H_mag = abs(H)./max(abs(H));  % Normalize to the maximum value
figure(4);
semilogx(f, 20*log(abs(H_mag)));
xlabel('Frequency [Hz]');
ylabel('Amplitude [dB]');
ylim([-350 0]); %RS75
%ylim([-0.3 0.3]); %PS95 
title('Normalized Frequency Response')
legend('0.25 Volume', '0.50 Volume', '0.75 Volume', '1.00 Volume');
grid on;

%% Filter at Each Octave Band from 125 Hz to 8000 Hz, then calc h_rms, plot at each octave band
f_center = [62.5 125 250 500 1000 2000 4000 8000];
nBands = length(f_center);
[b, a] = createBandpassFilters(f_center, fs);
v_filtered = zeros(nBands, N_angles,length(h));
v_rms_band = zeros(nBands, N_angles);
N_angles = 1;

for bIdx = 1:nBands
    for ang = 1:N_angles
        v_filtered(bIdx, ang,:) = filter(b{bIdx}, a{bIdx}, V_temp(:,ang));
        v_rms_band(bIdx, ang) = sqrt(sum(v_filtered(bIdx, ang,:).^2/length(v_filtered(bIdx, ang,:))));
    end
end


%% FUNCTIONS %%
% Bandpass Filter Function
function [b, a] = createBandpassFilters(f_center, fs)

    f_center = [62.5 125 250 500 1000 2000 4000 8000];
    nBands = length(f_center);
    b = cell(1, nBands);
    a = cell(1, nBands);

for k = 1:nBands
    f_low  = f_center(k) * 2^(-1/2);
    f_high = f_center(k) * 2^(1/2);

    [b{k}, a{k}] = butter(3, [f_low f_high] / (fs/2), "bandpass");
end

end

%% FFT Function
function [X, f] = FFT(x, dt) 
    %N = length(x);
    N = size(x,1);   % number of samples
    X_unshifted = fft(x)*dt;
    X = circshift(X_unshifted, ceil(N/2-1), 1);
    f = (-N/2 +1: N/2).'/(dt*N); % Compute the frequency vector for the FFT output
end

%% IFFT Function
function x = IFFT(X, dt)    % output = functionName(arg1, arg2, ...)     FastFourierTransform = ;
    N = length(X);
    X_shifted = circshift(X, -ceil(N/2-1), 1);
    x = ifft(X_shifted)/dt;
end

%% Generate Noise Function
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