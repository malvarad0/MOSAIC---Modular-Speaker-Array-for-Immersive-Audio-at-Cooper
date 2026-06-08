% ME393: Mechanical Engineering Project
% Start Date: Decemeber 15th 2025
% End Date: January  4th 2026
% Speaker Data Post Processing 

clc; close all; clear all;

% Setup Data 
V = readmatrix('Test247cm.csv');
%V = readmatrix('61.6cm.csv'); %RS75
%V = readmatrix('61cm_PS95.csv'); %PS95 
%V = readmatrix('60cm_tang.csv'); %Tang W3-136SA

%V = readmatrix('RS75_Cylinder_Test2_268cm_REDO.csv');

% save data as .wav after testing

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

N_trials = 5;
out_signal = repmat(x_trial, N_trials, 1);
out_signal = out_signal./max(abs(out_signal))*3.5;

% Calculate the Impulse and Frequency Response
N_angles = 360;
h = zeros(N,N_angles);

for ii = 1:N_angles
    V_temp = reshape(V(:,ii), N, N_trials);
    [V_FFT, f] = FFT(V_temp, dt);
    V_FFT = mean(V_FFT, 2);
    
    X_FFT = FFT(x_trial, dt);
    H(:,ii) = V_FFT./X_FFT;
    h = IFFT(H,dt);
end

%%
figure;
plot(t, V_temp);

figure;
semilogx(f, 20*log10(abs(V_FFT)));
% do at different levels 
%% Plotting
figure(1);
plot(t_tot, V);
title('Voltage vs Time');
xlabel('Time [s]')
ylabel('Voltage [V]')
%ylim([-0.15 0.15]); %RS74 limit
%ylim([-0.3 0.3]); %PS95
%ylim([-0.1 0.1]);
legend('0 deg', '45 deg', '90 deg', '135 deg', '180 deg', '225 deg', '270 deg', '315 deg', '360 deg');
grid on;

% impulse response
figure(2);
plot(t, h);
xlabel('Time [s]')
xlim([0 0.02]);
ylabel('Amplitude [WU]')
%ylim([-150 400]); %RS75 limits
%ylim([-2500 2500]); %PS95 limits
% ylim([-200 200]) %Tang limits
title('Impulse Response')
grid on
legend('0 deg', '45 deg', '90 deg', '135 deg', '180 deg', '225 deg', '270 deg', '315 deg', '360 deg');

% frequency response
figure(3);
semilogx(f, 20*log10(abs(H)));
xlabel('Frequency [Hz]');
ylabel('Amplitude [dB]');
ylim([-350 0]); %RS75
%ylim([-0.3 0.3]); %PS95 
title('Frequency Response')
grid on
legend('0 deg', '45 deg', '90 deg', '135 deg', '180 deg', '225 deg', '270 deg', '315 deg', '360 deg', Location='southwest');

% normalized frequency response
H_mag = abs(H)./max(abs(H));  % Normalize to the maximum value
figure(4);
semilogx(f, 20*log10(abs(H_mag)));
xlabel('Frequency [Hz]');
ylabel('Amplitude [dB]');
ylim([-350 0]); %RS75
%ylim([-0.3 0.3]); %PS95 
title('Normalized Frequency Response')
grid on
legend('0 deg', '45 deg', '90 deg', '135 deg', '180 deg', '225 deg', '270 deg', '315 deg', '360 deg', Location='southwest');

%% Filter at Each Octave Band from 125 Hz to 8000 Hz, then calc h_rms, plot at each octave band
f_center = [62.5 125 250 500 1000 2000 4000 8000];
nBands = length(f_center);

[b, a] = createBandpassFilters(f_center, fs);

h_filtered = zeros(nBands, N_angles,length(h));
h_rms_band = zeros(nBands, N_angles);

for bIdx = 1:nBands
    for ang = 1:N_angles
        h_filtered(bIdx, ang,:) = filter(b{bIdx}, a{bIdx}, h(:,ang));
        h_rms_band(bIdx, ang) = sqrt(sum(h_filtered(bIdx, ang,:).^2/length(h_filtered(bIdx, ang,:))));
    end
end

% Polar Plot for each Filtered Impulse Reponse
figure(5); clf;
pax = polaraxes; hold(pax, 'on');
angs = deg2rad(0:1:359);
angs = [angs, angs(1)];   %close loop
h_rms_band = 20*log10(h_rms_band./(20*10^-6));
h_rms_band = [h_rms_band,h_rms_band(:,1)];

polarplot(pax, angs, h_rms_band, 'LineWidth', 1.8);

%title('Tang W3 Speaker, Test 1');
title('Speaker Test 1');
%title('RS75, Cylindrical Speaker, Test 2');
subtitle('247 cm distance');
rlim([0 95]); %RS75 limit
%rlim([0 125]); %PS95 limit
legend('63 Hz','125 Hz','250 Hz','500 Hz','1000 Hz','2000 Hz','4000 Hz','8000 Hz');
grid on;


%% Frequency vs Azimuth Spectogram
% Prepare angle axis (0..359)
angles = 0:1:359;          % N_angles must be 360 in your script
if size(H_dB,2) == length(angles)
    % ok
else
    % if H has 360 columns but angles differ, adapt accordingly
    angles = linspace(0,360,size(H_dB,2));
end

% Optional: limit frequency range for plotting
f_max = 20000;
idx_f = f <= f_max;

% Build mesh and plot
figure(6); clf;
[Fgrid, Agrid] = meshgrid(f(idx_f), angles);   % note: meshgrid returns A x F swapped for pcolor
% pcolor expects X (angles) by Y (freq) grid; transpose H_dB accordingly
pcolor(angles, f(idx_f), H_dB(idx_f, :) );    % rows = freq, cols = angle
shading interp;
set(gca, 'YScale', 'log');
set(gca, 'YDir', 'normal');
xlabel('Azimuth Angle [deg]');
ylabel('Frequency [Hz]');
title('Spectrogram (Frequency vs Angle)');
subtitle('247 cm distance')
colormap turbo;
colorbar;
caxis([max(H_dB(:))-80, max(H_dB(:))]);   % show top 80 dB dynamic range


%% Azimuth vs Frequency Spectrogram

% Prepare dB matrix and clamp invalid values
H_dB = 20*log10(abs(H));                 % H is N_freq x N_angles
H_dB(~isfinite(H_dB)) = max(H_dB(:)) - 80; % replace -Inf/NaN with floor (80 dB below peak)

% Angle axis (0..359) and close loop to 360
angles = 0:1:359;
angles = [angles, 360];                  % length = N_angles+1
H_dB = [H_dB, H_dB(:,1)];                % now size = Nf x (N_angles+1)

% Limit frequency range (optional)
f_max = 20000;
idx_f = f <= f_max;
F = f(idx_f);                            % column vector length Nf_plot
C = H_dB(idx_f, :);                      % size Nf_plot x (N_angles+1)

% Create mesh and plot with angle on y, frequency on x
[Fx, Ay] = meshgrid(F, angles);          % Fx: (N_angles+1) x Nf_plot, Ay same
% pcolor expects C to be size(Y) x size(X) -> transpose C
figure(7); clf;
pcolor(F, angles, C.');                  % C.' is (N_angles+1) x Nf_plot
shading interp;
set(gca, 'YDir', 'normal');              % angle increases upward
set(gca, 'XScale', 'log');               % log frequency axis
xlabel('Frequency [Hz]');
ylabel('Azimuth Angle [deg]');
title('Spectrogram (Frequency vs Angle)');
subtitle('121 cm distance')

colormap turbo;
hcb = colorbar;
hcb.Label.String = 'Magnitude [dB]';

% Adjust color limits for visibility (tweak as needed)
caxis([max(C(:)) - 80, max(C(:))]);      % show top 80 dB dynamic range

% Improve tick formatting for log axis
xticks([20 50 100 200 500 1000 2000 5000 10000 20000]);
xticklabels({'20','50','100','200','500','1k','2k','5k','10k','20k'});

%% Save Values at 1000/8000 Hz for 0, 90, 180 and 270 deg
% 1000 Hz
% h_rms_band_30 = [h_rms_band(5,1), 
%     h_rms_band(5, 3),
%     h_rms_band(5, 5),
%     h_rms_band(5, 7)];

% 8000 Hz
h_rms_band_8000Hz = [h_rms_band(8,1),
    h_rms_band(8, 3),
    h_rms_band(8, 5),
    h_rms_band(8, 7)];



%% FUNCTIONS 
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
    N = length(x);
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

%% Spectogram Function 
function [plotHandle] = plot_spect(t,f,Gxx_set,Gxx_ref,type)
    % Calls the imagesc() function to plot a spectrogram. Input the time
    % and frequency vectors, and the Gxx matrix. Include the Gxx_ref value
    % for dB calculations.
    
    if nargin<1
        error('Not enough input arguments')
    end
    
    if nargin<4
        Gxx_ref = 0;
    end
    
    if nargin<5
        type = 0;
    end
    
    if Gxx_ref > 0
        Gxx_set = 10*log10(Gxx_set/Gxx_ref);
        titlestring = ('Spectrogram (dB)');
    else
        titlestring = ('Spectrogram (V^2/Hz)');
    end
    
    df = f(2)-f(1);
    dt = t(2)-t(1);
    fs = 1/dt;
    
    if type == 0
        plotHandle = imagesc(t,f,Gxx_set);
    elseif type == 1
        plotHandle = pcolor(t,f,Gxx_set);
        set(gca,'YScale','log');
    end
    set(gca,'YDir','normal','FontSize',12);
    colorbar();
%     ylim([df 0.8*fs/2]);
    xlabel('Time (s)','FontSize',14)
    ylabel('Frequency (Hz)','FontSize',14)
    title(titlestring)
end

%% Combine '270cm_redo.csv' and '270cm_redo_last2.csv' files into one file
csv1 = readmatrix('270cm_redo.csv');
csv2 = readmatrix('270cm_redo_last2.csv');

csv1(:, end-1:end) = csv2; % Replace last two columns of csv1 with csv2
writematrix(csv1, '270cm_redo_fixed.csv');% Write updated matrix back to CSV


%% Compute filtered frequency responses (FFT of filtered IRs)
% H_filtered = zeros(nBands, N_angles, N);  % nBands × angles × freq bins
% 
% for bIdx = 1:nBands
%     for ang = 1:N_angles
%         h_temp = squeeze(h_filtered(bIdx, ang, :));   % 44100×1
%         H_filtered(bIdx, ang, :) = FFT(h_temp, dt);   % store FFT
%     end
% end
% 
% % Plot frequency responses for all angles for a chosen band
% bandToPlot = 8;   % example: 250 Hz band (index 3)
% 
% figure(5); clf; hold on;
% 
% for ang = 1:N_angles
%     H_mag = abs(squeeze(H_filtered(bandToPlot, ang, :)));  % 44100×1
%     semilogx(f, 20*log10(H_mag));
%     %plot(f, 20*log10(H_mag))
% end
% 
% xlabel('Frequency [Hz]');
% ylabel('Amplitude [dB]');
% title(sprintf('Filtered Frequency Response — %g Hz Band', f_center(bandToPlot)));
% grid on;
% 
% legend('0°','45°','90°','135°','180°','225°','270°','315°');
