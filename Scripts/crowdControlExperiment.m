function [] = crowdControlExperiment()
    populationSizes = 100;
    crossoverProbs = 0.6;
    
    mainResultsDir = 'crowd_control_results_EA';
    if ~exist(mainResultsDir, 'dir')
        mkdir(mainResultsDir);
    end
    
    %for p = 1:length(populationSizes)
            popSize = populationSizes;
            cp = crossoverProbs;
            
            folderName = sprintf('%s/pop%d_cp%.1f', mainResultsDir, popSize, cp);
            if ~exist(folderName, 'dir')
                mkdir(folderName);
            end
            
            fprintf('Running experiment with population size = %d and crossover probability = %.1f\n', popSize, cp);
            results = Crowd_Control(popSize, cp, folderName);
            
            save(sprintf('%s/results.mat', folderName), 'results');
            
            fprintf('Experiment completed. Results saved to %s\n', folderName);
            fprintf('------------------------------------------------------\n');
    %end
end