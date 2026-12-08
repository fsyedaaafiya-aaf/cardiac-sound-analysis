%% CEN/BME464 - DSP project - Filter Frequency-Response Figures
% Requires MATLAB Signal Processing Toolbox.
% Creates Figures 11 and 12 for the DSP report.
% Frequencies are at Fs = 4000 Hz; plots show single-pass magnitude responses.
% Final preprocessing uses zero-phase filtfilt, whose effective magnitude
% response (away from boundary effects) is the squared single-pass response.
clc; close all;
Fs = 4000;
lowHz = 25;
highHz = 400;
Wn = [lowHz highHz] / (Fs/2);
nfft = 8192;

%% Figure 11: Representative FIR / IIR comparison, 25-400 Hz
% FIR order 100; Butterworth prototype order 6;
% Chebyshev I prototype order 4, 0.5 dB passband ripple.
[bFIR,aFIR] = deal(fir1(100,Wn,'bandpass',hamming(101)),1);
[bBW,aBW] = butter(6,Wn,'bandpass');
[bCH,aCH] = cheby1(4,0.5,Wn,'bandpass');
[HFIR,f] = freqz(bFIR,aFIR,nfft,Fs);
[HBW,~] = freqz(bBW,aBW,nfft,Fs);
[HCH,~] = freqz(bCH,aCH,nfft,Fs);
fig11 = figure('Color','w','Name','Figure 11 - FIR vs IIR Frequency Response');
plot(f,20*log10(max(abs(HFIR),1e-8)),'LineWidth',1.6); hold on;
plot(f,20*log10(max(abs(HBW),1e-8)),'LineWidth',1.6);
plot(f,20*log10(max(abs(HCH),1e-8)),'LineWidth',1.6);
xline(lowHz,'--','25 Hz'); xline(highHz,'--','400 Hz');
xlabel('Frequency (Hz)'); ylabel('Single-pass magnitude (dB)');
title('Figure 11. FIR vs IIR bandpass frequency responses');
legend('FIR order 100','Butterworth prototype order 6', ...
    'Chebyshev I prototype order 4','Location','northeast');
grid on; xlim([0 800]); ylim([-100 5]);
exportgraphics(fig11,'11_FIR_IIR_Frequency_Response.png','Resolution',200);

%% Figure 12: Butterworth order comparison, 25-400 Hz
fig12 = figure('Color','w','Name','Figure 12 - Butterworth Filter Orders');
for order = [2 4 6]
    [b,a] = butter(order,Wn,'bandpass');
    [H,f] = freqz(b,a,nfft,Fs);
    plot(f,20*log10(max(abs(H),1e-8)),'LineWidth',1.6, ...
        'DisplayName',sprintf('Prototype order %d',order));
    hold on;
end
xline(lowHz,'--','25 Hz'); xline(highHz,'--','400 Hz');
xlabel('Frequency (Hz)'); ylabel('Single-pass magnitude (dB)');
title('Figure 12. Effect of Butterworth prototype order');
legend('Location','northeast'); grid on;
xlim([0 800]); ylim([-100 5]);
exportgraphics(fig12,'12_Butterworth_Order_Comparison.png','Resolution',200);

fprintf('Saved:\n  11_FIR_IIR_Frequency_Response.png\n');
fprintf('  12_Butterworth_Order_Comparison.png\n');
fprintf('Note: Figures show single-pass freqz responses, not filtfilt effective response.\n');
