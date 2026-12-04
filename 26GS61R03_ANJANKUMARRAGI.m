clear;
close all;
run('PILOT.m')
num_QAM_symbols = 1280;
QAM_bits = num_QAM_symbols*6;
bits = randi([0 1],QAM_bits,1);
scrambler_seed = [1 1 0 1 0 1 0 0 1];
scrambledBits = zeros(QAM_bits,1);
reg = scrambler_seed;
for k = 1:numel(bits)
    scrambledBits(k) = reg(9);
    feedback = xor(reg(5),reg(9));
    reg = [feedback ,reg(1:8)];
end
scrambledBits = double(xor(bits,scrambledBits));
b=scrambledBits;
QAM_symbols = zeros(num_QAM_symbols,1);
for k = 0:num_QAM_symbols-1
    I = (1-2*b(6*k+1))*(4-(1-2*b(6*k+3))*(2-(1-2*b(6*k+5))));
    Q = (1-2*b(6*k+2))*(4-(1-2*b(6*k+4))*(2-(1-2*b(6*k+6))));
    QAM_symbols(k+1) = (I+1*1i*Q)/sqrt(42);
end
disp(QAM_symbols)
disp(size(QAM_symbols))
Tx_frame = [pilot_QAM_symbols(:);QAM_symbols(:)];
display(Tx_frame)
%% Transmit RRC pulse shaping
% Keep EPA_fD300_channels.mat in the SAME folder as DATA.m
fileName = 'EPA_fD300_channels.mat';
folderName = fileparts(mfilename('fullpath'));

% If the file is not found in that folder, ask for it instead
if ~isfile(fullfile(folderName, fileName))
    [fileName, folderName] = uigetfile('*.mat', 'Select the EPA channel file');
    if isequal(fileName, 0)
        error('Please select the EPA channel .mat file.');
    end
end

channelData = load(fullfile(folderName, fileName), ...
    'Hs', 'tapIndex', 'metadata');

L = 8;          % Waveform samples per symbol
rrcSpan = 10;   % RRC filter span in symbols

% The channel file uses one stored sample per symbol.
rrcPulse = rcosdesign(0.35, rrcSpan, L, 'sqrt');
txwaveform = upfirdn(Tx_frame, rrcPulse, L, 1);
txwaveform = txwaveform(:);

%% ------------------------------------------------------------------------
%  EVERYTHING BELOW THIS LINE IS THE CORRECTED / IMPROVED PART
%  (channel + receiver: LS estimation, ZF equalization, GLRT detection)
%% ------------------------------------------------------------------------

%% Settings
numPackets = 10;            % number of channel realizations to average (1 to 100)
                            % use 1 for a quick test, more packets = smoother BER curve
EbN0_dB = 0:2:20;
numSNR = length(EbN0_dB);

plotPacket = 1;             % packet used for constellations, spectra, eye diagrams
plotEbN0 = 12;              % Eb/N0 (dB) used for those plots
[~, plotIndex] = min(abs(EbN0_dB - plotEbN0));

% Variables used for the channel impulse response (CIR) plots
hPlot = [];      % true time-varying taps of the plotted packet
hLSplot = [];    % LS estimate of the plotted packet at plotEbN0

%% Things that are the same for every packet
pilots = pilot_QAM_symbols(:);
numPilots = length(pilots);
numData = length(QAM_symbols);

% MATLAB tap indices [1 2 3 4 7] give delays [0 1 2 3 6] symbols.
% At 8 samples per symbol, those become [0 8 16 24 48] samples.
delays = double(channelData.tapIndex(:)) - 1;
numTaps = length(delays);
maxDelay = max(delays);
tapDelays = delays * L;

% Time grids (in symbol periods) used to interpolate the channel
numChannelSamples = size(channelData.Hs, 2);       % 2000 stored samples
channelTime = (0:numChannelSamples-1).';
numTxSamples = numel(txwaveform);
numRxSamples = numTxSamples + max(tapDelays);
rxTime = (0:numRxSamples-1).' / L;

if rxTime(end) > channelTime(end)
    error('The transmit waveform and channel tail exceed the stored channel duration.');
end
txIndex = (1:numTxSamples).';

% Receive (matched) filter and sampling positions
matchedFilter = conj(flip(rrcPulse(:)));
firstSample = 1 + rrcSpan * L;                      % two RRC filter delays removed
numRxSymbols = length(Tx_frame) + maxDelay;
sampleIndices = firstSample + (0:numRxSymbols-1).' * L;

% Energy per symbol of the transmitted waveform (should be close to 1)
Es = sum(abs(txwaveform).^2) / length(Tx_frame);
fprintf('Energy per symbol after RRC filter, Es = %.4f (should be about 1)\n', Es);

% LS matrix built from the known pilots
% (only the rows where all taps see pilot symbols, so no unknown data is involved)
pilotRows = (maxDelay+1:numPilots).';
A = zeros(length(pilotRows), numTaps);
for k = 1:numTaps
    A(:, k) = pilots(pilotRows - delays(k));
end

% Compress the pilot fit with a QR decomposition (used again in the GLRT)
[Qpilot, R] = qr(A, 0);

% All 64 points of the normalized 64-QAM constellation
levels = [-7 -5 -3 -1 1 3 5 7];
[Igrid, Qgrid] = ndgrid(levels, levels);
constellation = (Igrid(:) + 1i * Qgrid(:)) / sqrt(42);

% The receiver makes the same scrambling sequence (same seed as the
% transmitter) so that it can descramble the detected bits.
reg = scrambler_seed;
scrambleSeq = zeros(QAM_bits, 1);
for k = 1:QAM_bits
    scrambleSeq(k) = reg(9);
    feedback = xor(reg(5), reg(9));
    reg = [feedback, reg(1:8)];
end

% Space to store the results of every packet and every Eb/N0
BER_zf   = zeros(numPackets, numSNR);
BER_glrt = zeros(numPackets, numSNR);
SER_zf   = zeros(numPackets, numSNR);
SER_glrt = zeros(numPackets, numSNR);
NMSE_ls  = zeros(numPackets, numSNR);

%% Main loop: channel -> noise -> LS -> ZF -> GLRT -> BER
for packet = 1:numPackets

    %% 1. Apply the time-varying EPA channel
    % h has 2000 rows (stored time samples) and 5 columns (taps).
    h = double(squeeze(channelData.Hs(packet, :, :)));

    % One coefficient per tap at every waveform sample.
    hWave = interp1(channelTime, h, rxTime, 'linear');

    % The received waveform is the sum of the five faded, delayed copies.
    rxChannel = zeros(numRxSamples, 1);
    for tap = 1:numTaps
        rxIndex = txIndex + tapDelays(tap);
        rxChannel(rxIndex) = rxChannel(rxIndex) ...
            + hWave(rxIndex, tap) .* txwaveform;
    end

    % Channel output without noise (only needed for the constellation plot)
    if packet == plotPacket
        filteredWithoutNoise = conv(rxChannel, matchedFilter);
        symbolsWithoutNoise = filteredWithoutNoise(sampleIndices);
    end

    % Keep the true taps of the plotted packet for the CIR figures
    if packet == plotPacket
        hPlot = h;
    end

    % True channel at the data symbols (only used to measure the NMSE)
    hTrue = h(numPilots+1 : numPilots+numData, :);

    for ii = 1:numSNR

        %% 2. Add noise, matched filter, and downsample
        EbN0 = 10^(EbN0_dB(ii) / 10);
        N0 = Es / (6 * EbN0);          % 6 bits per symbol, Es = 1

        noise = sqrt(N0 / 2) * ...
            (randn(size(rxChannel)) + 1i * randn(size(rxChannel)));

        rxFiltered = conv(rxChannel + noise, matchedFilter);
        rx = rxFiltered(sampleIndices);

        %% 3. LS channel estimation (from the pilots)
        yPilot = rx(pilotRows);
        hLS = A \ yPilot;

        % NMSE of the estimate compared with the true channel at the data samples
        estError = hTrue - hLS.';
        NMSE_ls(packet, ii) = mean(sum(abs(estError).^2, 2)) ...
                            / mean(sum(abs(hTrue).^2, 2));

        %% 4. ZF equalization
        % Expand the five taps to seven positions, including the two zeros.
        hFull = zeros(maxDelay + 1, 1);
        hFull(delays + 1) = hLS;

        % Predict the pilot echo that falls on the data part and remove it.
        pilotEcho = conv([pilots; zeros(numData, 1)], hFull);
        yData = rx(numPilots+1:end) - pilotEcho(numPilots+1:end);

        % Convolution matrix of the estimated channel: yData = H * data
        H = sparse(convmtx(hFull, numData));
        dataZF = H \ yData;            % zero forcing = (pseudo) inverse of H

        % Hard decision on the ZF output (nearest constellation point)
        [~, nearest] = min(abs(dataZF - constellation.').^2, [], 2);
        zfSymbols = constellation(nearest);

        %% 5. GLRT detection
        % The neighbouring symbols are taken from the ZF decisions.
        frameGuess = [pilots; zfSymbols];
        pilotPart = Qpilot' * yPilot;  % same for every symbol, so computed once
        detected = zeros(numData, 1);

        for j = 1:numData
            symbolIndex = numPilots + j;
            rxRows = symbolIndex + delays;

            % Which transmitted symbols contribute to these received samples
            txIndices = rxRows - delays.';
            insideFrame = txIndices >= 1 & txIndices <= length(frameGuess);

            B = zeros(numTaps, numTaps);
            B(insideFrame) = frameGuess(txIndices(insideFrame));
            currentSymbol = (txIndices == symbolIndex);

            yTest = [pilotPart; rx(rxRows)];
            bestError = Inf;

            for m = 1:64
                B(currentSymbol) = constellation(m);

                % Refit the taps for this candidate and measure the error
                G = [R; B];
                hTest = G \ yTest;
                errorPower = sum(abs(yTest - G * hTest).^2);

                if errorPower < bestError
                    bestError = errorPower;
                    detected(j) = constellation(m);
                end
            end
        end

        %% 6. Symbols -> bits -> descramble -> compare with the ORIGINAL bits
        bitsZF   = xor(demapQAM64(zfSymbols), scrambleSeq);
        bitsGLRT = xor(demapQAM64(detected),  scrambleSeq);

        BER_zf(packet, ii)   = mean(bitsZF   ~= bits);
        BER_glrt(packet, ii) = mean(bitsGLRT ~= bits);
        SER_zf(packet, ii)   = mean(abs(zfSymbols - QAM_symbols(:)) > 1e-10);
        SER_glrt(packet, ii) = mean(abs(detected  - QAM_symbols(:)) > 1e-10);

        fprintf('Packet %2d, Eb/N0 = %2d dB, BER ZF = %.5f, BER GLRT = %.5f\n', ...
            packet, EbN0_dB(ii), BER_zf(packet, ii), BER_glrt(packet, ii));

        % Save the signals of the selected packet and Eb/N0 for the plots
        if packet == plotPacket && ii == plotIndex
            waveformWithNoise = rxChannel + noise;
            filteredWithNoise = rxFiltered;
            symbolsWithNoise = rx;
            symbolsAfterZF = dataZF;
            symbolsAfterGLRT = detected;
        hLSplot = hLS;          % LS estimate used for the CIR figures
        end
    end
end

%% Average over the packets
BER_zf_avg   = mean(BER_zf, 1);
BER_glrt_avg = mean(BER_glrt, 1);
SER_zf_avg   = mean(SER_zf, 1);
SER_glrt_avg = mean(SER_glrt, 1);
NMSE_avg     = mean(NMSE_ls, 1);

disp('   Eb/N0(dB)    BER ZF     BER GLRT    SER GLRT    NMSE LS (dB)');
disp([EbN0_dB.', BER_zf_avg.', BER_glrt_avg.', SER_glrt_avg.', 10*log10(NMSE_avg.')]);

%% Constellations
plotSNR = EbN0_dB(plotIndex);

% Select the data symbols, excluding pilots and the channel tail.
dataRows = numPilots + (1:numData);

stages = {QAM_symbols, ...
          symbolsWithoutNoise(dataRows), ...
          symbolsWithNoise(dataRows), ...
          symbolsAfterZF, ...
          symbolsAfterGLRT};

stageNames = {'Transmitted 64-QAM', ...
              'After EPA channel, before AWGN', ...
              'After EPA channel and AWGN', ...
              'After ZF equalization', ...
              'After GLRT detection'};

% Use the same I/Q limits in every figure.
axisLimit = 0;
for k = 1:numel(stages)
    z = stages{k}(:);
    axisLimit = max([axisLimit; abs(real(z)); abs(imag(z))]);
end
axisLimit = 1.05 * axisLimit;

for k = 1:numel(stages)
    figure('Name', stageNames{k}, 'NumberTitle', 'off');
    z = stages{k};

    plot(real(z), imag(z), '.', 'MarkerSize', 8);
    grid on;
    axis square;
    xlim([-axisLimit, axisLimit]);
    ylim([-axisLimit, axisLimit]);
    xlabel('In-phase (I)');
    ylabel('Quadrature (Q)');

    if k <= 2
        title(sprintf('%s (packet %d)', stageNames{k}, plotPacket));
    else
        title(sprintf('%s | E_b/N_0 = %g dB (packet %d)', ...
            stageNames{k}, plotSNR, plotPacket));
    end
end

%% Power spectra
Fs = double(channelData.metadata.sampleRate_Hz) * L;
psdWindow = hann(512);
overlap = 256;
nfft = 2048;

[Ptx, f] = pwelch(txwaveform, psdWindow, overlap, nfft, Fs, 'centered');
[Pclean, ~] = pwelch(rxChannel, psdWindow, overlap, nfft, Fs, 'centered');
[Pnoisy, ~] = pwelch(waveformWithNoise, psdWindow, overlap, nfft, Fs, 'centered');

figure('Name', 'Power spectra', 'NumberTitle', 'off');
plot(f/1e6, 10*log10(max(Ptx, realmin)), 'LineWidth', 1.2);
hold on;
plot(f/1e6, 10*log10(max(Pclean, realmin)), 'LineWidth', 1.2);
plot(f/1e6, 10*log10(max(Pnoisy, realmin)), 'LineWidth', 1.2);
grid on;
xlabel('Frequency (MHz)');
ylabel('Power spectral density (dB/Hz)');
title(sprintf('Baseband spectra | E_b/N_0 = %g dB', plotSNR));
legend('TX after RRC', 'RX before AWGN', 'RX after AWGN', ...
       'Location', 'best');

%% Eye diagrams
% Start at the first data symbol after accounting for filter delays.
txStart = 1 + rrcSpan*L/2 + numPilots*L;
rxStart = firstSample + numPilots*L;
eyeSamples = min(150, numData) * L;

txEye = txwaveform(txStart:txStart+eyeSamples-1);
rxEye = filteredWithNoise(rxStart:rxStart+eyeSamples-1);

eyediagram(real(txEye), 2*L);
title('Transmit eye diagram, I');

eyediagram(imag(txEye), 2*L);
title('Transmit eye diagram, Q');

eyediagram(real(rxEye), 2*L);
title(sprintf('Receive eye diagram, I | E_b/N_0 = %g dB', plotSNR));

eyediagram(imag(rxEye), 2*L);
title(sprintf('Receive eye diagram, Q | E_b/N_0 = %g dB', plotSNR));

%% Theoretical references (square 64-QAM)
M = 64;
bitsPerSymbol = 6;
EbN0_lin = 10.^(EbN0_dB / 10);
EsN0_lin = bitsPerSymbol * EbN0_lin;            % Es/N0 = 6 Eb/N0
Qf = @(x) 0.5 * erfc(x / sqrt(2));              % Gaussian Q function
a  = 1 - 1/sqrt(M);
g  = 3 / (2*(M-1));                             % 64-QAM constant

% (a) AWGN, no fading (exact symbol error, Gray-mapped BER approximation)
q = Qf(sqrt(2*g*EsN0_lin));
SER_awgn = 4*a*q - 4*a^2*q.^2;
BER_awgn = SER_awgn / bitsPerSymbol;

% (b) Flat Rayleigh fading, perfect channel knowledge (average over fading)
mu = sqrt(g*EsN0_lin ./ (1 + g*EsN0_lin));
SER_ray = 4*a*0.5*(1 - mu) ...
        - 4*a^2*(0.25 - (mu/pi).*(pi/2 - atan(mu)));
BER_ray = SER_ray / bitsPerSymbol;

%% BER versus Eb/N0
% Zero errors cannot be shown on a log axis, so they become gaps in the line.
berZFplot = BER_zf_avg;
berZFplot(berZFplot == 0) = NaN;
berGLRTplot = BER_glrt_avg;
berGLRTplot(berGLRTplot == 0) = NaN;

figure('Name', 'BER', 'NumberTitle', 'off');
semilogy(EbN0_dB, berZFplot, 's-', 'LineWidth', 1.5);
hold on;
semilogy(EbN0_dB, berGLRTplot, 'o-', 'LineWidth', 1.5);
semilogy(EbN0_dB, BER_awgn, 'k--', 'LineWidth', 1.2);
semilogy(EbN0_dB, BER_ray, 'r-.', 'LineWidth', 1.2);
grid on;
ylim([1e-4 1]);
xlabel('E_b/N_0 (dB)');
ylabel('Bit error rate');
title(sprintf('64-QAM BER over EPA channel (%d packets)', numPackets));
legend('LS + ZF', 'LS + ZF + GLRT', 'AWGN theory (no fading)', ...
       'Flat Rayleigh theory (perfect CSI)', 'Location', 'southwest');

%% SER versus SNR
% Convert Eb/N0 to Es/N0 because 64-QAM carries 6 bits per symbol.
SNR_dB = EbN0_dB + 10*log10(6);

serZFplot = SER_zf_avg;
serZFplot(serZFplot == 0) = NaN;
serGLRTplot = SER_glrt_avg;
serGLRTplot(serGLRTplot == 0) = NaN;

figure('Name', 'SER versus SNR', 'NumberTitle', 'off');
semilogy(SNR_dB, serZFplot, 's-', 'LineWidth', 1.5);
hold on;
semilogy(SNR_dB, serGLRTplot, 'o-', 'LineWidth', 1.5);
grid on;
xlabel('E_s/N_0 (dB)');
ylabel('Symbol error rate');
title(sprintf('64-QAM SER over EPA channel (%d packets)', numPackets));
legend('LS + ZF', 'LS + ZF + GLRT', 'Location', 'southwest');

%% NMSE of the LS channel estimate versus Eb/N0
figure('Name', 'LS channel estimation NMSE', 'NumberTitle', 'off');
plot(EbN0_dB, 10*log10(NMSE_avg), 'o-', 'LineWidth', 1.5);
grid on;
xlabel('E_b/N_0 (dB)');
ylabel('NMSE (dB)');
title(sprintf('LS channel estimation NMSE (%d packets)', numPackets));

%% Probability of correct detection versus SNR
% Pd is the probability that a transmitted 64-QAM symbol is detected
% correctly, so Pd = 1 - SER (measured over all data symbols and packets).
Pd_zf   = 1 - SER_zf_avg;
Pd_glrt = 1 - SER_glrt_avg;
Pd_awgn = 1 - SER_awgn;
Pd_ray  = 1 - SER_ray;

figure('Name', 'Probability of detection', 'NumberTitle', 'off');
plot(EbN0_dB, Pd_zf, 's-', 'LineWidth', 1.5);
hold on;
plot(EbN0_dB, Pd_glrt, 'o-', 'LineWidth', 1.5);
plot(EbN0_dB, Pd_awgn, 'k--', 'LineWidth', 1.2);
plot(EbN0_dB, Pd_ray, 'r-.', 'LineWidth', 1.2);
grid on;
ylim([0 1.02]);
xlabel('E_b/N_0 (dB)');
ylabel('Probability of correct symbol detection P_d');
title(sprintf('64-QAM probability of detection (%d packets)', numPackets));
legend('LS + ZF', 'LS + ZF + GLRT', 'AWGN theory (no fading)', ...
       'Flat Rayleigh theory (perfect CSI)', 'Location', 'southeast');

%% Actual versus estimated channel impulse response (CIR)
% Packet plotPacket at Eb/N0 = plotSNR dB. The LS estimate is ONE fixed set
% of taps, so it is compared with the true taps at three instants of the
% data part (first, middle and last data symbol). Unused delays are zero.
cirIdx   = [1, round(numData/2), numData];
cirNames = {'Actual, first data symbol', 'Actual, middle data symbol', ...
            'Actual, last data symbol'};

hActual = zeros(maxDelay+1, numel(cirIdx));
for q = 1:numel(cirIdx)
    hActual(delays+1, q) = hPlot(numPilots + cirIdx(q), :).';
end
hEstimated = zeros(maxDelay+1, 1);
hEstimated(delays+1) = hLSplot;

figure('Name', 'Actual vs estimated CIR', 'NumberTitle', 'off');
subplot(2,1,1);
bar(0:maxDelay, abs([hActual, hEstimated]), 'grouped');
grid on;
xlabel('Tap delay (symbols)');
ylabel('|h|');
title(sprintf('Actual vs LS-estimated CIR | E_b/N_0 = %g dB (packet %d)', ...
      plotSNR, plotPacket));
legend([cirNames, {'LS estimate (pilots)'}], 'Location', 'best');

subplot(2,1,2);
phActual = angle(hActual);    phActual(hActual == 0) = NaN;
phEst    = angle(hEstimated); phEst(hEstimated == 0) = NaN;
plot(0:maxDelay, phActual, 'o', 'MarkerSize', 7);
hold on;
plot(0:maxDelay, phEst, 'k*', 'MarkerSize', 10, 'LineWidth', 1.2);
grid on;
xlabel('Tap delay (symbols)');
ylabel('Phase (rad)');
ylim([-pi pi]);
legend([cirNames, {'LS estimate (pilots)'}], 'Location', 'best');

% Tap-by-tap view: how each true tap moves over the packet compared with
% the single LS estimate (this shows the effect of the Doppler spread).
figure('Name', 'Taps over the packet vs LS estimate', 'NumberTitle', 'off');
nAxis = (1:numData).';
for k = 1:numTaps
    subplot(numTaps, 1, k);
    plot(nAxis, abs(hPlot(numPilots + nAxis, k)), 'LineWidth', 1.2);
    hold on;
    plot([1 numData], abs(hLSplot(k))*[1 1], 'r--', 'LineWidth', 1.2);
    grid on;
    ylabel(sprintf('|h|, d=%d', delays(k)));
    if k == 1
        title(sprintf('True tap magnitude over the data part vs LS estimate | E_b/N_0 = %g dB', plotSNR));
        legend('Actual', 'LS estimate', 'Location', 'best');
    end
end
xlabel('Data symbol index');

% Numerical CIR comparison (first data symbol)
fprintf('\nCIR comparison, packet %d, Eb/N0 = %g dB\n', plotPacket, plotSNR);
fprintf('  delay   |h| actual   |h| estimated   error |h_est - h_actual|\n');
for k = 1:numTaps
    fprintf('  %3d     %.4f       %.4f          %.4f\n', delays(k), ...
        abs(hActual(delays(k)+1, 1)), abs(hLSplot(k)), ...
        abs(hLSplot(k) - hActual(delays(k)+1, 1)));
end

%% Local function: 64-QAM symbols -> bits (same bit order as the transmitter)
function bitsOut = demapQAM64(symbols)
    I = real(symbols) * sqrt(42);
    Q = imag(symbols) * sqrt(42);
    aI = abs(I);
    aQ = abs(Q);

    % Bit order of every symbol: [I1 Q1 I2 Q2 I3 Q3]
    bitGroups = [I < 0, Q < 0, aI >= 4, aQ >= 4, ...
                 (aI < 2 | aI >= 6), (aQ < 2 | aQ >= 6)];

    bitsOut = reshape(bitGroups.', [], 1);
end