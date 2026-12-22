function [allsubjlayer,allprocsubjid,allsubjcoldistr,allsubjstat,underthreshold] = layervalues(region,typeofcon,varargin)
% Run the first lvl GLM on each subject data in a specific ROI and save the ß/contrast estimates for each layer.
%
% ToDo: Details of the script
% INPUTS:
%
% 
% OUTPUTS:
%   
% example call:
%   the typeofcon parameter is hardcoded in the BK_firstlvlanalysis for calcualtion layer dependent stat, however it controls here the selection which we based on the the vertex stat.
%  for the layer stat, it always produces all the conditions ß value and I create the contrast
%   estimates post hoc in R (02.12.2025)
% see firstlvlanalysis.m, BK_layer_analysis_stats for more detail of the
% meaning of the contrast type selection
%
% 
% focus on vertices which shoe the effect of pain in each levels of
% cognition
% [S1_nociceptivecolumns,procesubjid,columndistr]=layervalues('S1','painlvls','visualization','no');
%   focus on vertices with main effect (conjunction type analysis)
% [pIns_percentsignalchange,procesubjid,columndistr]=layervalues('pIns','maineff+int','visualization','no')
%   focus on vertices with main effect (conjunction type analysis)
% [S2_smoothedindiviudalimgs,procesubjid,columndistr]=layervalues('S2','maineff+int','visualization','no','SELECTEDCOLUMNS','smoothed1thr',subjectids,allsubjid)
%   focus on vertices with main effect (conjunction type analysis) BUT with
%   NO compcor calculation (had to remove the compcor regressors from the
%   estimation)- the aim argument need to be set.
% [S1_nocmpcrlaminarestimation,procesubjid,columndistr]=layervalues('S1','maineff+int','visualization','no','aim','glmestimate_nocompcor')
% allsubjid={7349, 7356, 7361, 7375,...
%          7383, 7402, 7403, 7404,...
%          7405, 7408, 7414, 7415,...
%          7425, 7426, 7433, 7434,...
%          7435, 7443, 7444, 7445,...
%          7448, 7449, 7452, 7453,...
%          7454, 7455, 7456, 7457,...
%          7468, 7469, 7482, 7484, 7485}

% 
% 
% s
% by default the function use all subjects' data, do not do visualization
% of the indiviudal funcitonal ROI, and select only the top 200 vertex
% pairs("columns")
% sampledROI
%
% For saving and quick visualization the following livescripts can be used:
% C:\Users\lenov\Documents\GitHub\LaminarfMRI_inPainPerception\layervalues_saveoutput.mlx
% C:\Users\lenov\Documents\GitHub\LaminarfMRI_inPainPerception\1st_level_analysis\visualize_differentcolumnarselection.mlx
% 
% Balint Kincses
% balint.kincses@uk-essen.de
% 2025

    p = inputParser;

    % Required arguments
    addRequired(p, 'region', @ischar);
    addRequired(p, 'typeofcon', @ischar);

    % Optional arguments with default values
    %these are all the 34 subjects:
    allsubjid={7349, 7356, 7361, 7375, 7376,...
         7383, 7402, 7403, 7404,...
         7405, 7408, 7414, 7415,...
         7425, 7426, 7433, 7434,...
         7435, 7443, 7444, 7445,...
         7448, 7449, 7452, 7453,...
         7454, 7455, 7456, 7457,...
         7468, 7469, 7482, 7484, 7485};
    defpathtosubjdata='C:\Users\lenov\Documents\layerfMRI_DATA\groupavg_correctBET\';
    selectedcolumnvalue='200';
    aims='glmestimate';
    addOptional(p, 'subjectids', allsubjid, @iscell);
    addOptional(p, 'visualization', 'no', @ischar);
    addOptional(p, 'pathtosubjdata', defpathtosubjdata, @ischar);
    addOptional(p, 'SELECTEDCOLUMNS', selectedcolumnvalue, @ischar);
    addOptional(p, 'aim', aims, @ischar);
    

    % Parse inputs
    parse(p, region,typeofcon, varargin{:});
    
    % Extract values
    subjid = p.Results.subjectids;
    visualize = p.Results.visualization;
    pathtosubj = p.Results.pathtosubjdata;
    selectedcolumns = p.Results.SELECTEDCOLUMNS;
    aim = p.Results.aim;

    % Display values
    fprintf('We process in region: %s, number of subjects: %d \n', region,length(subjid));
    if length(subjid)<7
        fprintf('the following subjects: %d\n', subjid{:});
    else
        warning('The number of subjects >7, only the first seven is written out')
        fprintf('the following subjects: %d\n', subjid{1:7});
    end

    plotidx=0;
    allsubjlayer=cell(length(subjid),1);
    allsubjcoldistr=cell(length(subjid),1);
    allsubjstat=cell(length(subjid),1);
    underthreshold=cell(length(subjid),1);
    for subj=subjid       
        columnartsfile=[pathtosubj num2str(subj{:}) '\functionalmasks\interimdata_rwls_' region 'raw.mat'];
        if exist(columnartsfile,"file")

            disp([num2str(subj{:}) ' subject columnar info r'])
            plotidx=plotidx+1;
            [stat,layerwisestat,columndistribution,underthethrehsoldvertexnumber]=BK_layer_sampling_pain_study_pipeline(subj,aim,region,'raw',visualize,typeofcon,selectedcolumns);
            
            allsubjlayer{plotidx}=layerwisestat;
            allsubjcoldistr{plotidx}=columndistribution;
            allsubjstat{plotidx}=stat;
            allprocsubjid(plotidx)=subj{:};
            underthreshold{plotidx}=underthethrehsoldvertexnumber;
        else
            fprintf('%d subject has missing %s file\n',subj{:},columnartsfile)
        end
%     
    end

end