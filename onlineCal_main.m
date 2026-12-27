% Fourier Ptychography Reconstruction 
% Main File
% Regina Eckert, 10/17/16
% Modified by Zack Phillips, 04/17/18

%Derived from code developed by Lei Tian, lei_tian@alum.mit.edu
%For ref: Lei Tian, et.al, Biomedical Optics Express 4, 2376-2389 (2014).

%% Input Parameters
addpath('Utilities');

%Input and output directories
base_dir = ['.' filesep 'data1' filesep]; % <--- PATCH: Pointing to data1

% This is the file header - _input or _output_selfCal will be appended
in_file = 'LED_RT';

% Determine Calibration Type
% Determine Calibration Type
% opts.position_calibration_type='no_calibration';
% opts.position_calibration_type='precalibrated';
% opts.position_calibration_type='online_nonrigid';
 opts.position_calibration_type='online_rigid';
% opts.position_calibration_type='online_rigid_smooth';
% opts.position_calibration_type='simulated_annealing';
    
outDir=[base_dir 'results\'];
imgDir=base_dir;

% Determine if this method requires us to fit to a rigid transform or not
if contains(opts.position_calibration_type, 'online') && ~contains(opts.position_calibration_type, 'nonrigid')
    opts.fitRigidTransform = true;
else
    opts.fitRigidTransform = false;
end

newBk=false;
useUserNA=false;
use_calibrationNA=true; % <--- PATCH: true to use NA_cal from selfCal
NA_user=0.50;

use_dpc_initialization=0; % <--- PATCH: Set to 0 (dpc_phaseimaging.m is missing)
% Options
nUsed=0; %0=all; -1=BF; >0, use that # sorted from lowest to highest NA
z0=0; %Defocus amount (um)
opts.tol = 1; %tol: maximum change of error allowed in two consecutive iterations
opts.maxIter = 12; %maxIter: maximum iterations 
opts.minIter = 25; %minIter: minimum iterations
opts.monotone = 1; %monotone (1, default)
opts.iters = 1; %Initialize iteration counter

% Display parameters
opts.display = 1; %display: display results (0: no (default) 1: yes)
opts.mode = 'real'; %mode: display in 'real' space or 'fourier' space

% Propagation type
opts.Prop_mode=0;

% Regularization & other processing controls
opts.OP_alpha = 10; %OP_alpha: regularization parameter for Object
opts.OP_beta =1; %OP_beta: regularization parameter for Pupil
opts.calbratetol = 1e-1;
opts.saveIterResult=false;

% Parameters for darkfield calibration
opts.scanRange=1;
opts.radialPenalty=0;
opts.gradIter=1;

% Parameters for removal of outliers
opts.transMethod='rigidScale';
opts.transAlpha=2;
opts.transScale=0.5;
opts.transTol=0.05;
opts.n_r=1;

%% FFT Operators
F = @(x) ifftshift(fft2(fftshift(x))); 
Ft = @(x) ifftshift(ifft2(fftshift(x))); 
upsamp = @(x) padarray(x,[(nObj(1)-NsampR(1))/2,(nObj(2)-NsampR(2))/2]);  

%% Load data
dataset=load([base_dir in_file '_input.mat']);

mag = dataset.metadata.objective.system_mag .* dataset.metadata.objective.mag;
NA_obj = dataset.metadata.objective.na;
dpix_c = dataset.metadata.camera.pixel_size_um;
lambda = dataset.metadata.illumination.wavelength_um;
zLED = dataset.metadata.illumination.z_distance_mm*10^3;

freqUV_design=dataset.metadata.source_list.na_design./lambda;
freqUV_cal=dataset.metadata.source_list.na_init./lambda;

NA_cal=dataset.metadata.self_cal.na_cal;
t_cal=dataset.metadata.self_cal.time_cal_s;
DFI=dataset.metadata.self_cal.DFI;

I=dataset.data;
NsampR=size(I);
numImg=NsampR(3);
NsampR=NsampR(1:2);

IbkThr=300;
Bk= dataset.metadata.bk;
IBk= mean(Bk)'; 

if IBk(1)>IbkThr 
    IBk(1)=IbkThr;
end
for ii=2:length(IBk)
    if IBk(ii)>IbkThr
        IBk(ii)=IBk(ii-1); 
    end
end

I = double(I);
I = I - repmat(permute(IBk,[3 2 1]), [NsampR 1]);
I(I<0)=0; 

%Make the output directory if it does not already exist
if ~exist(outDir, 'dir')
    mkdir(outDir) 
end

%% Load pre-calibration data
if contains(opts.position_calibration_type, 'precalibrate') || contains(opts.position_calibration_type, 'online') 
    pre_calibration_data = load([base_dir in_file '_output_selfCal.mat']);
    NA_cal=pre_calibration_data.metadata.self_cal.na_cal;
end

%% Process according to options

con=NsampR(1).*dpix_c./mag; 

if use_calibrationNA
    freqUV=freqUV_cal;
else
    freqUV=freqUV_design;
end

illumNA=sqrt(sum(freqUV.^2,2)).*lambda;
[illumNA,idx]=sort(illumNA);
I=I(:,:,idx);
freqUV=freqUV(idx,:);
freqUV_cal=freqUV_cal(idx,:);
freqUV_design=freqUV_design(idx,:);
DFI=DFI(idx);

if nUsed==0
    idxUsed=1:numImg;
elseif nUsed<0
    idxUsed=~DFI;
else
    idxUsed=1:nUsed;
end

illumNA=illumNA(idxUsed);
I=I(:,:,idxUsed);
freqUV=freqUV(idxUsed,:);
DFI=DFI(idxUsed);
numImg=length(idxUsed); 

if useUserNA 
    NA=NA_user; 
elseif use_calibrationNA
    NA=NA_cal; 
else
    NA=NA_obj; 
end

%% Set up system
[nObj, w_NA, x,y, u0, v0, k0]=defineSystem(lambda, NA, mag, dpix_c, NsampR, illumNA,opts.n_r);

sumI=sum(I,3)/size(I,3);

if use_dpc_initialization
    opts.O0 = initDPC( I, freqUV.*lambda, illumNA, NA_obj, lambda, dpix_c./mag, NsampR, nObj );
else
    opts.O0 = imresize(sqrt(sumI),nObj); 
end

% Calibrate relative intensity of each LED
relInt=cos(asin(illumNA)) .^ 4.15; 
opts.scale = ones(numImg,1); 
opts.P0 = w_NA; 
opts.Ps = w_NA; 
opts.H0 =defineProp(lambda, z0, k0, opts.Prop_mode); 

opts.F = F; 
opts.Ft = Ft; 
opts.con=con; 

%spatial coordiates for object space
opts.x_obj=x;
opts.y_obj=y;

opts.dpix_mF=(dpix_c/mag)*NsampR(1)/nObj(1); 
opts.freqUV_design=freqUV_design(idxUsed,:);

%% Reconstruct
% --- PATCH: Pass DFI mask into opts for rigid fit exclusion ---
opts.DFI = DFI; 
% ---------------------------------------------------------------

[objR, Pupil, errorR, scaleR, freqUV_final, t_total] = fpmFunc(I, nObj, freqUV, opts);

%% Plot
outFile = in_file; 
param = outFile;

% Phase sign convention: original script plotted -angle(objR).
% flipPhase = true  -> plot +angle(objR) (flipped relative to original)
% flipPhase = false -> plot -angle(objR) (original behaviour)
flipPhase = true;
if flipPhase
    phaseObj = angle(objR);
else
    phaseObj = -angle(objR);
end
figH=figure(); imagesc(phaseObj); 
axis image; colormap gray; axis off; title(['Phase(Obj); param = ' param ]); colorbar; set(figH,'color','w')

figH=figure(); imagesc(abs(objR)); axis image; colormap gray; title(['abs(Obj); param = ' param ]); colorbar; set(figH,'color','w')

figH=figure(); imagesc(angle(Pupil)); axis image; title(['Phase(Pupil); param = ' param ]); colorbar; set(figH,'color','w'); colormap gray
figH=figure(); imagesc(abs(Pupil)); axis image; title(['Amplitude(Pupil); param = ' param ]); colorbar; set(figH,'color','w')

figure();
hold on;

plot(freqUV_design(:,1), freqUV_design(:,2), 'ro', 'MarkerSize', 6, 'LineWidth', 1);
plot(freqUV_cal(:,1),    freqUV_cal(:,2),    'bs', 'MarkerSize', 6, 'LineWidth', 1);
plot(freqUV(:,1),        freqUV(:,2),        'g^', 'MarkerSize', 6, 'LineWidth', 1);
plot(freqUV_final(:,1),  freqUV_final(:,2),  'kx', 'MarkerSize', 7, 'LineWidth', 1.5);

axis equal;
grid on;
box on;
xlabel('NA_x');
ylabel('NA_y');
title('LED Positions: Design / Init / Final');
legend('Designed', 'Precalibrated', 'Initialization', 'Final', 'Location', 'best');

allUV = [freqUV_design; freqUV_cal; freqUV; freqUV_final];
xPad = 0.05 * range(allUV(:,1));
yPad = 0.05 * range(allUV(:,2));
xlim([min(allUV(:,1)) - xPad, max(allUV(:,1)) + xPad]);
ylim([min(allUV(:,2)) - yPad, max(allUV(:,2)) + yPad]);

hold off;

%% Save
obj=objR;
pupil=Pupil;
NA_used=NA;
NA_self_cal=NA_cal;
cost=errorR;
dpix_recon=(dpix_c./mag)*NsampR(1)./nObj(1); 
source_list_na=freqUV_final.*lambda;
source_list_na_design=freqUV_design.*lambda;
source_list_na_cal=freqUV_cal.*lambda;
source_list_na_init=freqUV.*lambda;
t_self_cal=t_cal;
wavelength=lambda;
runVar.IbkThr=IbkThr;
runVar.OP_alpha=opts.OP_alpha;
runVar.OP_beta=opts.OP_beta;
runVar.maxIter=opts.maxIter;

outDir = [base_dir 'results' filesep];

if ~exist(outDir, 'dir')
    mkdir(outDir)
end

save([outDir in_file '_output_selfCal.mat'], 'obj', 'pupil', 'NA_used', 'NA_obj', 'NA_self_cal', 'cost', 'dpix_recon', ...
    'source_list_na', 'source_list_na_design', 'source_list_na_init', 't_self_cal', 't_total', 'wavelength', 'runVar')

%% Sample + Fourier overlap view
figure();
subplot(1,2,1);
imagesc(abs(objR));
axis image off; colormap gray; colorbar;
title('Reconstructed Sample (Amplitude)');

subplot(1,2,2);
fCut = NA_obj / lambda;
kMax = max(sqrt(sum(freqUV_final.^2, 2))) + fCut;
res = 500;
kx = linspace(-kMax, kMax, res);
ky = linspace(-kMax, kMax, res);
[KX, KY] = meshgrid(kx, ky);

coverage = zeros(res, res);
for ii = 1:size(freqUV_final, 1)
    disk = (KX - freqUV_final(ii,1)).^2 + (KY - freqUV_final(ii,2)).^2 <= fCut^2;
    coverage = coverage + disk;
end

imagesc(kx, ky, coverage);
set(gca, 'YDir', 'normal');
axis image; colormap jet; colorbar;
title('Fourier Overlap Coverage');
xlabel('k_x (1/\mum)'); ylabel('k_y (1/\mum)');
hold on;
th = linspace(0, 2*pi, 200);
for ii = 1:size(freqUV_final, 1)
    xCirc = freqUV_final(ii,1) + fCut*cos(th);
    yCirc = freqUV_final(ii,2) + fCut*sin(th);
    plot(xCirc, yCirc, 'w-', 'LineWidth', 0.5);
end
hold off;
