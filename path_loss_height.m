clc;clear;
load('ITU_Tropical.mat');
%load('Bands.mat');
%% For AM
%d_c = d_am;
 %h_c = h_am;
 %f_c = f_am_thz_bands;
 %trans_c = AM_Tr_band;
%% For ITU
d_c = d_itu';
 f_c = f_itu_thz_bands';
 h_c = h_itu';
 todb = @(arr) squeeze(10*log10(1./arr));
 totr = @(arr) squeeze(1./(10.^(arr./10)));
 trans_c = totr(ITU_Att_band);
%% For LBLRTM
%d_c = d_c_lblrtm;
%f_c = f_c_lblrtm_thz_bands;
%h_c = h_c_lblrtm;
%trans_c = LBLRTM_Tr_band;

%%
[ff, dd, hh] = meshgrid(f_c, d_c, h_c);
f=0.9396;
distance = [10,50,100];
colormap_custom = lines(length(distance));
figure;
handles = [];
labels = {};
%% Display Path loss as a function of frequency-Band1
rmse_array = zeros(101,3);
for a=1:length(distance)
    d = distance(a);
    transmission_orig = zeros(size(h_c));
    transmission_pred = zeros(size(h_c));
    path_loss_orig = zeros(size(h_c));
    path_loss_pred = zeros(size(h_c));
    for b = 1:length(h_c)
        h = h_c(b);
        % Calculate transmittance
        transPred = ModelTransmittance(f, h, d);
        transmission_pred(b) = transPred;

        %  original transmittance values
        transOrig = interp3(ff, dd, hh, trans_c, f, d, h);
        transmission_orig(b) = transOrig;

        % Calculate path loss from Akthar hoca's method
        [PLspread_dB_Pred, PLabs_dB_Pred] = Trans2PL(f, d, transPred);
        path_loss_pred(b) = PLabs_dB_Pred+PLspread_dB_Pred;

        [PLspread_dB_Orig, PLabs_dB_Orig] = Trans2PL(f, d, transOrig);
        path_loss_orig(b) = PLabs_dB_Orig+PLspread_dB_Orig;
        % Collecting root squared values in array
        mse = (path_loss_pred(b) - path_loss_orig(b)).^2;
        rmse_array(b,a) =  mse;

       
    end
    scatterHandle=scatter(h_c, path_loss_orig, 10, '^', 'filled', 'DisplayName', ['ITU  ', 'd = ' num2str(d)], 'MarkerFaceColor', colormap_custom(a, :), 'MarkerEdgeColor', 'k','LineWidth', 0.5);
    hold on;
    % Plot predicted path loss with lines
    plotHandle=plot(h_c, path_loss_pred, '-', 'DisplayName', ['Proposed  d = ' num2str(d) ], 'Color', colormap_custom(a, :), 'LineWidth', 2);
    hold on;
    handles = [handles; scatterHandle; plotHandle];
    labels{2*a-1} = ['ITU d = ' num2str(d)];
    labels{2*a} = ['Proposed d = ' num2str(d)];

    
    
    % plot(h_c, path_loss_orig, 'o-', 'DisplayName', ['Height = ' num2str(d) ' - Original']);
    % hold on;
    % plot(h_c, path_loss_pred, 's-', 'DisplayName', ['Height = ' num2str(d) ' - Predicted']);
    % hold off;
    % % Set plot properties
    % xlabel('Altitude (m)');
    % ylabel('Path Loss (dB)');
    % title('Path Loss vs Altitude - Distance');
    % % Add legend
    % legend('Location', 'best');
    % 
    % hold on;
end

%% Calculating rmse
legend(handles, labels, 'Location', 'best');
hold on;
rmse = sqrt(mean(rmse_array(:)));
max_value = max(rmse_array(:));

normalized_rmse = rmse/max_value;
disp(['rmse is : ' num2str(normalized_rmse)]);
text(0.5, 0.5, ['RMSE: ' num2str(normalized_rmse)], 'Units', 'normalized', 'FontSize', 12, 'BackgroundColor', 'w');
%Set plot properties
xlabel('Altitude (m)');
ylabel('Path Loss (dB)');
title('Path Loss vs Altitude');
legend('Location', 'best');


































%% Calculate Transmittance from Model
function transPred = ModelTransmittance(f,h,d)
% Input:
% f: Frequency 0.79025-0.90974,0.93002-0.93969 THz
% h: Height 0:1000m
% d: Distance 1:100m
if any((f<0.790248000109568) | (f>0.939696000516415))
    error('The input frequency is out of modeled band {f: 0.7902-0.9097,0.93-0.9397 THz}')
end
if any((f>0.909744000434876) & (f<0.930024000490084))
    error('The input frequency is out of modeled band {f: 0.7902-0.9097,0.93-0.9397 THz}')
end
if any(d<1 | d>100)
    error('The input distance is out of modeled range d: 1-100m')
end
if any(h<0 | h>1000)
    error('The input height is out of modeled range d: 0-1000m')
end
% First for a given frequency "f" calculate coefficients

load("ITU_Tropical.mat","itu_thz_band1","itu_thz_band2");
Band1 = itu_thz_band1;
Band2 = itu_thz_band2;
load("ITU_Tropical_Coeff.mat","CoeffExpFit_Band1_B1_A1","CoeffExpFit_Band1_B1_B1","CoeffExpFit_Band1_B2_A2","CoeffExpFit_Band1_B2_B2");
% compute Coefficients
% BAND-1
[~,Idxmin] = min([min(abs(Band1-f)),min(abs(Band2-f))]);
if Idxmin == 1% f lies in BAND-1
    a = sum(CoeffExpFit_Band1_B1_A1'.*(f.^[8,7,6,5,4,3,2,1,0]));
    b = CoeffExpFit_Band1_B1_B1;
elseif Idxmin == 2% f lies in BAND-2
    a = sum(CoeffExpFit_Band1_B2_A2'.*(f.^[4,3,2,1,0]));
    b = CoeffExpFit_Band1_B2_B2;
else
    error('something wrong in the code')
end
% Now use the computed coefficent "b","a" in equation bH = a*exp(-b*x),aH=1
% For BAND-1, and BAND-2
bH = a*exp(b*h);
aH=1;
transPred = aH*exp(bH*d);
end
%% Trans-2-PathLoss
function [PLspread_dB , PLabs_dB] = Trans2PL(Freq_THz,d,Trans)
Freq_Hz = Freq_THz.*1e12;
% Trans(Trans<0)=0;
if ~isempty(Trans(Trans<0))
    error('Transmittance is less than zero at this settings')
end
SR = d;
% Absorption Coefficients K(f)
% From equation 3.6 in Akhtars Disertation
AbsCoeff = (-log(Trans))./SR;
% Total Absorption Loss [dB]
% From equation 3.4 in Akhtars Disertation
AbsorptionLoss_dB = AbsCoeff.*SR.*10.*log10(2.71828);
PLabs_dB = AbsorptionLoss_dB;
% Plspread = (SR*Freq_Hz./1e6)/10^(27.55/20);
% From equation 3.8 in Akhtars Disertation
PLspread_dB = 20.*log10(SR) + ...
    20.*log10(Freq_Hz./1e6)+20*log10(4*pi*1e6/3e8);%-GtdB-GrdB;
% Total Path Loss [dB]
end