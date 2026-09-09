function ica_add_toolboxes()
% ICA_ADD_TOOLBOXES  Put the external toolboxes the ICA pipeline needs on the path.
%
%   FastICA               - the ICA algorithm (fastica.m)
%   SPM12                 - image I/O + display backend for CANlab
%   CanlabCore            - fmri_data/atlas objects, montage(), load_atlas, resample_space
%   Neuroimaging_Pattern_Masks - anatomical underlays + the canlab2024 atlases
%
% >>> EDIT these four paths to match your machine. <<<

FASTICA  = 'C:\Work\Toolboxes\FastICA-master';
SPM12    = 'C:\Work\Toolboxes_general\spm12';
CANLAB   = 'C:\Work\Toolboxes\CanlabCore\CanlabCore';
PATTERNS = 'C:\Work\Toolboxes\Neuroimaging_Pattern_Masks';

addpath(FASTICA);
addpath(SPM12);                 % SPM root only (not genpath)
addpath(genpath(CANLAB));
addpath(genpath(PATTERNS));
end
