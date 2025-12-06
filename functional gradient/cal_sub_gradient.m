%% Computate individual gradient
%% 2024.12.27

%load group gradient
load('/home/Desktop/data/group_gradient.mat');
group_g = gm.gradients{1,1};

% read sublist
fileID = fopen('/home/Desktop/data/sublist.txt', 'r');
if fileID == -1
    error('Cannot open the file！');
end

subjects = textscan(fileID, '%s'); 
subjects = subjects{1}; 
fclose(fileID);

fprintf('The list of subjects IDs: \n');
disp(subjects);
fprintf('Total number of subjects: %d\n', length(subjects));

% Set the paths for input data and output data
input_dir = '/home/Desktop/data/input/'; 
output_dir = '/home/Desktop/data/FG/';

% load ROI mask
roi_file = '/home/Desktop/data/mask/resliced_mask.nii.gz';
roi_mask = load_untouch_nii(roi_file);
mask_data = roi_mask.img;

% Find the indices of the voxels in the mask
mask_idx = find(mask_data > 0);

% Get the spatial coordinates of voxels
[X_dim, Y_dim, Z_dim] = size(mask_data);
[mask_x, mask_y, mask_z] = ind2sub([X_dim, Y_dim, Z_dim], mask_idx);
voxel_coords = [mask_x, mask_y, mask_z]';

% Process each participant
for i = 1:length(subjects)
    subject = subjects{i};
    subject_folder = fullfile(input_dir, ['sub-' subject]);
    fmri_file = fullfile(subject_folder, 'fmri_resliced.nii.gz');
    
    fprintf('Start processing the subjects %s...\n', subject);
    
    % Set output path for each subject
    output_sub_dir = fullfile(output_dir, subject); % 输出文件夹路径
    if ~exist(output_sub_dir, 'dir')
        mkdir(output_sub_dir);
    end
    
    % load 4D fMRI data
    nii = load_untouch_nii(fmri_file); 
    fmri_data = nii.img; 

    % get the dimension of fMRI
    [X, Y, Z, T] = size(fmri_data); 

    % reshape fMRI to [voxels × volumes] matrix
    fmri_2d = reshape(fmri_data, [], T); 

    % extract time series of ROI
    voxel_ts = fmri_2d(mask_idx, :);

    fprintf('number of voxels: %d\n', size(voxel_ts, 1));
    fprintf('number of timespoints: %d\n', size(voxel_ts, 2));
    fprintf('time series extraction complete！\n');
    
    % transpose matrix
    voxel_ts_transposed = voxel_ts';

    % computaion correlation
    correlation_matrix = corr(voxel_ts_transposed);

    % Fisher Z transform
    z = fisherz(correlation_matrix);
    z(isinf(z)) = 0;
    
    % Calculate individual gradient
    fprintf('start to align individual gradient\n');
    Galign = GradientMaps('kernel','cs','approach','dm','alignment','pa');
    Galign = Galign.fit(z,'reference',group_g);

    % Save individual gradient
    gradient_output = fullfile(output_dir,subject,'gradient_aglign.mat');
    gradient_values = Galign.aligned{1,1};
    save(gradient_output, "gradient_values");

    fprintf('%s done!\n\n', subject);
end
fprintf('all subjects done！\n\n');
