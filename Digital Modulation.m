% Digital Communications Final Project - Part I 
% Performance of OOK, PRK, and BFSK Modulation 

clear; 
close all; 
clc;

% Simulation Parameters
numBits = 1000000;                              % Number of bits per SNR value
snr_dB_range = 0:3:60;                      % SNR range in dB
numSNRPoints = length(snr_dB_range);

% Initialize BER arrays for each modulation scheme
ber_OOK = zeros(1, numSNRPoints);                 
ber_PRK = zeros(1, numSNRPoints);
ber_BFSK = zeros(1, numSNRPoints);                

% Generate random binary data
bitStream = randi([0 1], 1, numBits);           

% Initialize placeholders for built-in functions (if needed later)
ber_OOK_builtin = zeros(1, numSNRPoints);     
ber_PRK_builtin = zeros(1, numSNRPoints);     
ber_BFSK_builtin = zeros(1, numSNRPoints);   

% Modulator Definitions
ook_constellation = [0, 1];   % OOK levels: 0 and 1
prk_constellation = [-1, 1];  % PRK levels: -1 and 1

for idx = 1:numSNRPoints
    snrLinear = 10^(snr_dB_range(idx)/10); % Convert SNR from dB to linear scale
    
    % OOK (On-Off Keying)
    ook_modulated = bitStream; % Bit value directly maps to signal
    
    power_OOK = mean(abs(ook_modulated).^2); 
    noisePower_OOK = power_OOK / snrLinear;
    noise_OOK = sqrt(noisePower_OOK) * randn(1, numBits); 
    ook_received = ook_modulated + noise_OOK;
    
    ook_detected = real(ook_received) >= 0.5; 
    numErrors_OOK = biterr(bitStream, ook_detected); 
    ber_OOK(idx) = numErrors_OOK / numBits;
    
    % PRK (Phase Reversal Keying)
    prk_modulated = 2 * bitStream - 1; % Map 0?-1, 1?+1
    power_PRK = mean(abs(prk_modulated).^2);
    noisePower_PRK = power_PRK / snrLinear;
    noise_PRK = sqrt(noisePower_PRK / 2) * randn(1, numBits);
    prk_received = prk_modulated + noise_PRK;
    
    prk_detected = real(prk_received) > 0;
    numErrors_PRK = biterr(bitStream, prk_detected);
    ber_PRK(idx) = numErrors_PRK / numBits;
    
    % BFSK (Binary Frequency Shift Keying)
    bfsk_modulated = ones(1, numBits);
    bfsk_modulated(bitStream == 1) = 1i;
    
    power_BFSK = mean(abs(bfsk_modulated).^2);
    noisePower_BFSK = power_BFSK / snrLinear;
    noise_BFSK = sqrt(noisePower_BFSK/2) * (randn(1, numBits) + 1i * randn(1, numBits));
    bfsk_received = bfsk_modulated + noise_BFSK;
    
    realPartEnergy = real(bfsk_received).^2;
    imagPartEnergy = imag(bfsk_received).^2;
    bfsk_detected = imagPartEnergy > realPartEnergy;
    
    numErrors_BFSK = biterr(bitStream, bfsk_detected);
    ber_BFSK(idx) = numErrors_BFSK / numBits;
end
% Built-in modulation settings
M_OOK = 2;
M_PRK = 2;

% Built-in Function Implementation
for idx = 1:numSNRPoints
    snrLinear = 10^(snr_dB_range(idx)/10);
    %for fsk for sampling rate 8
    for_fsk= snr_dB_range(idx)-(10 * log10(8)); %snr of noise must be adjusted for oversampling to avoid it using number of samples fs
    fsk_snrLinear = 10^(for_fsk/10);
    % OOK using pammod
    ook_modulated_builtin = pammod(bitStream, M_OOK, 0, 'gray');  
    ook_modulated_builtin = 0.5 * (ook_modulated_builtin + 1);  % Normalize to [0, 1]

    power_OOK_builtin = mean(abs(ook_modulated_builtin).^2);
    noisePower_OOK_builtin = power_OOK_builtin / snrLinear;
    noise_OOK_builtin = sqrt(noisePower_OOK_builtin) * randn(size(ook_modulated_builtin));
    ook_received_builtin = ook_modulated_builtin + noise_OOK_builtin;

    ook_detected_builtin = real(ook_received_builtin) >= 0.5;
    ber_OOK_builtin(idx) = biterr(bitStream, ook_detected_builtin) / numBits;

    % PRK using pskmod (equivalent to BPSK)
    prk_modulated_builtin = pskmod(bitStream, M_PRK);  % Maps 0?-1, 1?+1
    power_PRK_builtin = mean(abs(prk_modulated_builtin).^2);
    noisePower_PRK_builtin = power_PRK_builtin / snrLinear;
    noise_PRK_builtin = sqrt(noisePower_PRK_builtin / 2) * randn(size(prk_modulated_builtin));
    prk_received_builtin = prk_modulated_builtin + noise_PRK_builtin;

    prk_detected_builtin = pskdemod(prk_received_builtin, M_PRK);
    ber_PRK_builtin(idx) = biterr(bitStream, prk_detected_builtin) / numBits;

    % BFSK using fskmod/fskdemod
    M_BFSK = 2;              % Binary BFSK
    freqSep_Hz = 1;          % Frequency separation
    samplesPerSymbol = 8;    
    sampleRate_Hz = samplesPerSymbol;  % Set Fs = samplesPerSymbol

    bfsk_modulated_builtin = fskmod(bitStream, M_BFSK, freqSep_Hz, samplesPerSymbol, sampleRate_Hz);
    power_BFSK_builtin = mean(abs(bfsk_modulated_builtin).^2);
    noisePower_BFSK_builtin = power_BFSK_builtin / fsk_snrLinear;
    noise_BFSK_builtin = sqrt(noisePower_BFSK_builtin / 2) *(randn(size(bfsk_modulated_builtin)) + 1i * randn(size(bfsk_modulated_builtin)));
    bfsk_received_builtin = bfsk_modulated_builtin + noise_BFSK_builtin;

    bfsk_detected_builtin = fskdemod(bfsk_received_builtin, M_BFSK, freqSep_Hz, samplesPerSymbol, sampleRate_Hz);
    ber_BFSK_builtin(idx) = biterr(bitStream, bfsk_detected_builtin) / numBits;

    % Display progress
    fprintf('Processing SNR = %d dB completed\n', snr_dB_range(idx));
end

  
% Plot BER curves for manual implementation 
figure;
semilogy(snr_dB_range, ber_OOK, 'r-', 'LineWidth', 1);
hold on;
semilogy(snr_dB_range, ber_PRK, 'b-', 'LineWidth', 1);
semilogy(snr_dB_range, ber_BFSK, 'g-', 'LineWidth', 1);
grid on;
xlabel('SNR (dB)', 'FontSize', 10);
ylabel('Bit Error Rate (BER)', 'FontSize', 10);
title('BER vs SNR for OOK, PRK, and BFSK Modulation (Manual)', 'FontSize', 10);
legend('OOK', 'PRK', 'BFSK', 'Location', 'southwest');

text(40, 1e-2, 'PRK outperforms OOK due to better noise immunity', 'FontSize', 10);
text(40, 1e-3, 'BFSK requires 3 dB more SNR than PRK for same performance', 'FontSize', 10);

% Plot BER curves for built-in function implementation
figure;
semilogy(snr_dB_range, ber_OOK_builtin, 'r-', 'LineWidth', 1);
hold on;
semilogy(snr_dB_range, ber_PRK_builtin, 'b-', 'LineWidth', 1);
semilogy(snr_dB_range, ber_BFSK_builtin, 'g-', 'LineWidth', 1);
grid on;
xlabel('SNR (dB)', 'FontSize', 10);
ylabel('Bit Error Rate (BER)', 'FontSize', 10);
title('Performance Comparison Using Built-in Functions', 'FontSize', 10);
legend('OOK (PAM)', 'PRK (BPSK)', 'BFSK', 'Location', 'northeast');
% Performance of 2-ASK, 4-ASK, and 8-ASK Modulation


%% Step 2: Generate random binary data
bitStream = randi([0 1], 1, numBits);
bitStream = bitStream(1:floor(length(bitStream)/6)*6);  % Make divisible by LCM(1,2,3)

%% Step 3: Modulate the signal for M = 2, 4, 8

% ---------- M = 2 ---------- (2-ASK)
modOrder2 = 2;
bitsPerSymbol2 = log2(modOrder2);
numSymbols2 = length(bitStream) / bitsPerSymbol2;

symbols2 = bitStream;
askConstellation2 = [-1, 1];
modulatedASK2 = askConstellation2(symbols2 + 1);  % Map 0->-1, 1->1

% ---------- M = 4 ---------- (4-ASK)
modOrder4 = 4;
bitsPerSymbol4 = log2(modOrder4);
numSymbols4 = length(bitStream) / bitsPerSymbol4;

reshapedBits4 = reshape(bitStream, bitsPerSymbol4, []).';
binaryWeights4 = 2.^(bitsPerSymbol4 - 1:-1:0);  % ex: [2 1] for 4-ASK
symbols4 = reshapedBits4 * binaryWeights4.';   % Convert binary to decimal
askConstellation4 = [-3, -1, 1, 3];
modulatedASK4 = askConstellation4(symbols4 + 1);

% ---------- M = 8 ---------- (8-ASK)
modOrder8 = 8;
bitsPerSymbol8 = log2(modOrder8);
numSymbols8 = length(bitStream) / bitsPerSymbol8;

reshapedBits8 = reshape(bitStream, bitsPerSymbol8, []).';
binaryWeights8 = 2.^(bitsPerSymbol8 - 1:-1:0);  % ex: [4 2 1] for 8-ASK
symbols8 = reshapedBits8 * binaryWeights8.';    % Convert binary to decimal
askConstellation8 = -7:2:7;
modulatedASK8 = askConstellation8(symbols8 + 1);
% Step 4–7: Simulation Loop for 2-ASK, 4-ASK, and 8-ASK

ber_2ASK = zeros(1, numSNRPoints);
ber_4ASK = zeros(1, numSNRPoints);
ber_8ASK = zeros(1, numSNRPoints);

for idx = 1:numSNRPoints
    snrLinear = 10^(snr_dB_range(idx)/10);

    % ---------- M = 2 (2-ASK) ----------
    power_2ASK = mean(abs(modulatedASK2).^2);
    noisePower_2ASK = power_2ASK / snrLinear;
    noise_2ASK = sqrt(noisePower_2ASK) * randn(size(modulatedASK2));
    received_2ASK = modulatedASK2 + noise_2ASK;

    detectedSymbols2 = zeros(1, numSymbols2);
    for k = 1:numSymbols2
        [~, symbolIdx] = min(abs(received_2ASK(k) - askConstellation2));
        detectedSymbols2(k) = symbolIdx - 1;
    end
    numErrors_2ASK = sum(xor(symbols2, detectedSymbols2));
    ber_2ASK(idx) = numErrors_2ASK / numSymbols2;

    % ---------- M = 4 (4-ASK) ----------
    power_4ASK = mean(abs(modulatedASK4).^2);
    noisePower_4ASK = power_4ASK / snrLinear;
    noise_4ASK = sqrt(noisePower_4ASK) * randn(size(modulatedASK4));
    received_4ASK = modulatedASK4 + noise_4ASK;

    detectedSymbols4 = zeros(1, numSymbols4);
    for k = 1:numSymbols4
        [~, symbolIdx] = min(abs(received_4ASK(k) - askConstellation4));
        detectedSymbols4(k) = symbolIdx - 1;
    end

    numValues4 = length(detectedSymbols4);
    detectedBits4 = zeros(numValues4, bitsPerSymbol4);
    for b = 1:bitsPerSymbol4
        detectedBits4(:, b) = bitget(detectedSymbols4, bitsPerSymbol4 - b + 1);
    end
    detectedBits4 = reshape(detectedBits4.', 1, []);
    originalBits4 = reshape(reshapedBits4.', 1, []);
    numErrors_4ASK = sum(xor(originalBits4, detectedBits4));
    ber_4ASK(idx) = numErrors_4ASK / length(originalBits4);

    % ---------- M = 8 (8-ASK) ----------
    power_8ASK = mean(abs(modulatedASK8).^2);
    noisePower_8ASK = power_8ASK / snrLinear;
    noise_8ASK = sqrt(noisePower_8ASK) * randn(size(modulatedASK8));
    received_8ASK = modulatedASK8 + noise_8ASK;

    detectedSymbols8 = zeros(1, numSymbols8);
    for k = 1:numSymbols8
        [~, symbolIdx] = min(abs(received_8ASK(k) - askConstellation8));
        detectedSymbols8(k) = symbolIdx - 1;
    end

    numValues8 = length(detectedSymbols8);
    detectedBits8 = zeros(numValues8, bitsPerSymbol8);
    for b = 1:bitsPerSymbol8
        detectedBits8(:, b) = bitget(detectedSymbols8, bitsPerSymbol8 - b + 1);
    end
    detectedBits8 = reshape(detectedBits8.', 1, []);
    originalBits8 = reshape(reshapedBits8.', 1, []);
    numErrors_8ASK = sum(xor(originalBits8, detectedBits8));
    ber_8ASK(idx) = numErrors_8ASK / length(originalBits8);

    fprintf("SNR = %d dB done\n", snr_dB_range(idx));
end

%% Step 8: Plot BER vs. SNR (Manual Implementation)

figure;
semilogy(snr_dB_range, ber_2ASK, 'b-', 'LineWidth', 1.5);
hold on;
semilogy(snr_dB_range, ber_4ASK, 'r-', 'LineWidth', 1.5);
semilogy(snr_dB_range, ber_8ASK, 'g-', 'LineWidth', 1.5);
grid on;
xlabel('SNR (dB)', 'FontSize', 12);
ylabel('Bit Error Rate (BER)', 'FontSize', 12);
title('BER vs. SNR for 2-ASK, 4-ASK, 8-ASK (Manual)', 'FontSize', 14);
legend('2-ASK', '4-ASK', '8-ASK', 'Location', 'southwest');

%% Part 3 - Performance of BPSK, QPSK, and 4-QAM

numBits = 1000000;                            % Number of bits
snr_dB_range = 0:3:60;                   % SNR range in dB
numSNRPoints = length(snr_dB_range);

ber_BPSK = zeros(1, numSNRPoints);
ber_QPSK = zeros(1, numSNRPoints);
ber_QAM = zeros(1, numSNRPoints);

bitStream = randi([0 1], 1, numBits);    % Random bitstream

%% BPSK Modulation
bpskSymbols = 2 * bitStream - 1;         % 0 ? -1, 1 ? +1
power_BPSK = mean(bpskSymbols.^2);

%% QPSK and 4-QAM Modulation (Gray-coded, same constellation used)

reshapedBits_2 = reshape(bitStream, 2, []).';
numSymbols_2bit = size(reshapedBits_2, 1);

qpskSymbols = zeros(1, numSymbols_2bit);
qamSymbols = zeros(1, numSymbols_2bit);

for k = 1:numSymbols_2bit
    b1 = reshapedBits_2(k,1);
    b2 = reshapedBits_2(k,2);

    if     b1 == 0 && b2 == 0
        symbol = 1 + 1j;
    elseif b1 == 0 && b2 == 1
        symbol = -1 + 1j;
    elseif b1 == 1 && b2 == 1
        symbol = -1 - 1j;
    elseif b1 == 1 && b2 == 0
        symbol = 1 - 1j;
    end

    qpskSymbols(k) = symbol;
    qamSymbols(k) = symbol;
end

power_QPSK = mean(abs(qpskSymbols).^2);
power_QAM = mean(abs(qamSymbols).^2);

%% Simulation Loop
for idx = 1:numSNRPoints
    snrLinear = 10^(snr_dB_range(idx)/10);

    %% BPSK
    noise_BPSK = sqrt(power_BPSK / snrLinear) * randn(size(bpskSymbols));
    received_BPSK = bpskSymbols + noise_BPSK;
    detected_BPSK = received_BPSK > 0;
    numErrors_BPSK = sum(detected_BPSK ~= bitStream);
    ber_BPSK(idx) = numErrors_BPSK / numBits;

    %% QPSK
    noise_QPSK = sqrt(power_QPSK / snrLinear) *(randn(size(qpskSymbols)) + 1i * randn(size(qpskSymbols)));
    received_QPSK = qpskSymbols + noise_QPSK;

    bit_real_QPSK = real(received_QPSK) < 0;
    bit_imag_QPSK = imag(received_QPSK) < 0;

    detectedBits_QPSK = zeros(1, 2 * numSymbols_2bit);
    detectedBits_QPSK(1:2:end) = bit_imag_QPSK;
    detectedBits_QPSK(2:2:end) = bit_real_QPSK;

    numErrors_QPSK = sum(detectedBits_QPSK ~= bitStream);
    ber_QPSK(idx) = numErrors_QPSK / numBits;

    %% 4-QAM
    noise_QAM = sqrt(power_QAM / snrLinear) *(randn(size(qamSymbols)) + 1i * randn(size(qamSymbols)));
    received_QAM = qamSymbols + noise_QAM;

    bit_real_QAM = real(received_QAM) < 0;
    bit_imag_QAM = imag(received_QAM) < 0;

    detectedBits_QAM = zeros(1, 2 * numSymbols_2bit);
    detectedBits_QAM(1:2:end) = bit_imag_QAM;
    detectedBits_QAM(2:2:end) = bit_real_QAM;

    numErrors_QAM = sum(detectedBits_QAM ~= bitStream);
    ber_QAM(idx) = numErrors_QAM / numBits;

    fprintf("SNR = %d dB completed\n", snr_dB_range(idx));
end

%% Plot Results
figure;
semilogy(snr_dB_range, ber_BPSK, 'g-', 'LineWidth', 2, 'MarkerSize', 8);
hold on;
semilogy(snr_dB_range, ber_QPSK, 'b-', 'LineWidth', 2, 'MarkerSize', 8);
semilogy(snr_dB_range, ber_QAM,  'r-', 'LineWidth', 2, 'MarkerSize', 8);
semilogy(snr_dB_range, ber_4ASK, 'k-', 'LineWidth', 2, 'MarkerSize', 8);  % 4-ASK added

grid on;
xlabel('SNR (dB)', 'FontSize', 12);
ylabel('Bit Error Rate (BER)', 'FontSize', 12);
title('Performance Comparison of BPSK, QPSK, 4-QAM, and 4-ASK', 'FontSize', 14);
legend('BPSK', 'QPSK', '4-QAM', '4-ASK', 'Location', 'southwest');

