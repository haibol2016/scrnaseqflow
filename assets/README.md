# ![nfcore/test-datasets](docs/images/test-datasets_logo.png)

Test data to be used for automated testing with the nf-core pipelines

## Introduction

nf-core is a collection of high quality Nextflow pipelines.

## Documentation

nf-core/test-datasets comes with documentation in the `docs/` directory:

01. [Add a new  test dataset](https://github.com/nf-core/test-datasets/blob/master/docs/ADD_NEW_DATA.md)
02. [Use an existing test dataset](https://github.com/nf-core/test-datasets/blob/master/docs/USE_EXISTING_DATA.md)

## Data generation

### STARsolo / AlevinQC Testdata

Please ask [Olga Botvinnik](https://github.com/olgabot) for details on how this data was generated and subsetted.

### Subset FASTQ Testdata

The [testdata/subset_fastq] folder holds subsetted FASTQ files used by multiple module tests due to memory and time restrictions on CI services. The files were subsetted utilizing these commands:

```bash
zcat SRR8599150_S1_L001_R1_001.fastq.gz |head -n 5000 > SRR8599150_S1_L001_R1_001.sub5000.fastq
zcat SRR8599150_S1_L001_R2_001.fastq.gz |head -n 5000 > SRR8599150_S1_L001_R2_001.sub5000.fastq
```

## Samplesheet Format

The samplesheet format has been discussed in the community for ideally supporting all types of subworkflows in the main workflow. This means, that the example workflow uses a format of: `sample,fastq_1,fastq_2,protocol,expected_cells` as a header that is supported by all available tools. For a summary on the discussion that led to this decision, please have a look [here](https://github.com/nf-core/scrnaseq/issues/92).

As some tools (CellRanger specifically) use a one folder per sample approach, we will have a custom subprocess in the cellranger subworkflow that automatically groups samples together in a subfolder if they are replicates.

## Support

For further information or help, don't hesitate to get in touch on our [Slack](https://nfcore.slack.com) or [Click here for an invite](https://nf-core-invite.herokuapp.com/)
