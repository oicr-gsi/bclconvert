# Changelog
All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).
## [1.0.4] - 2026-12-22
### Changed
- updated the postprocessResults task module from bclconvert-scripts/1.1 to bclconvert-scripts/1.2. The runBclconvert.py script used by this task is unchanged between the two module versions.

## [1.0.3] - 2026-12-21
### Fixed
- [GBS-7653](https://jira.oicr.on.ca/browse/GBS-7653)
- Fixed an issue where basesMask was dropped from the samplesheet unless it started with an uppercase Y
- Converted basesMask to the BCL Convert OverrideCycles format (uppercase, ';' separators); '*' is expanded to explicit cycle counts using the run's RunInfo.xml
### Added
- added a disk runtime attribute

## [1.0.2]
### Changed
- SLURM-specific adjustments: path to the test folder had to change /oicr/data/archive -> /.mounts/labs/prod/

## [1.0.1] - 2026-10-27
### Added
- added dragenBinPath parameter which defaults to "/opt/dragen/4.5.4/bin/" as in the other dragen workflows

## [1.0.0] - 2024-10-12
### Changed
- Regression testing for multiple scenarios, validates in Jenkins
- runDir type is changed to the same type bcl2fastq uses
- README re-generated using gsi wdl tools
- default parameters adjusted according to [GBS-5046](https://jira.oicr.on.ca/browse/GBS-5046)
- workflows bclconvert and dragen-bclconvert fused into one
- output type changed to Pair[File,Map{String,String]], one for each of the fastqs
### Added
- added commands.txt file
- support lanes and basesMasks parameters
- added two modes - hps and dragen
- simplified inputs/outputs
- post-processing step

## [Unreleased] - 2024-05-29
Initial Implementation
- [GBS-5046](https://jira.oicr.on.ca/browse/GBS-5046)


