import os

project_path = '/nfs/turbo/umms-kykwan/projects/foxp1_seq/single_cell_multiome'
analysis_name = 'bonsai_clustering'
analysis_path = os.path.join(project_path, 'analysis', analysis_name)
figure_path = os.path.join(analysis_path, 'figures')
intermediate_data_path = os.path.join(analysis_path, 'intermediate_data')

for p in [figure_path, intermediate_data_path]:
    if not os.path.exists(p):
        os.makedirs(p)
