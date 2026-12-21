%%%% top level script for running audio syncing between behavioral audio files with CED
..... and add CED-synced timepoints to behavioral annotation tables
..... so that we can later get percept-responses synced to these timepoints
% must be run on server if any files are in Z:\Dropbox_backup\internal_data\restricted_PHI

clc; clear

datetime

op.sub = 'sap022'; 
op.ses = 'stut'; 
op.grouping_columns = {'task','run'}; 
op.exclude_criteria = {'filename','sub-sap022_ses-stut_recording-thinkpad-lapelmic.wav'}; 
op.landmarks_required = 0; 
op.max_file_work_time_minutes = 15; % move on if auto solution not resolved after this time

op.include_criteria = {}; % 
% op.include_criteria = {'step','C201'}; 
% op.include_criteria = {'step',{'Z001','C001'}}; 

op.show_qc_figs  = 0; 

paths = setpaths_dbs_learn(op); 
sync_in = paths.landmarks_file; 
op.annot_dir = paths.annot; % contains annot files to give synced times to
op.sync_table_savename = paths.sync_ses; 
op.qc_figs_savedir = paths.sync_qc; 
op.annotation_file_suffixes = {'annot-speech'}; 
op.master_data_suffix = 'CED_init'; 
op.master_data_varname = 'preprocCED'; 
op.master_data_fieldname = 'fileStartTime_dt'; 
op.eventwise_audvid_dir = paths.event_audvid; 
    op.event_audvid_buffer_sec = [1 1]; 



[sync_out, op_out] = sync_audio_and_annot(sync_in, op);