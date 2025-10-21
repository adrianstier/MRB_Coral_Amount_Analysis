# Contributing to MRB Coral Amount Analysis

Thank you for your interest in contributing to this project! This repository contains the analysis code and data for a published manuscript on coral-CAFI interactions.

## Types of Contributions

### 1. Bug Reports
If you find an error in the code or data:
- Open an issue describing the problem
- Include the script name and line number
- Provide error messages if applicable
- Suggest a fix if you have one

### 2. Code Improvements
If you have suggestions for improving the analysis:
- Fork the repository
- Create a new branch (`git checkout -b feature/improvement-name`)
- Make your changes
- Submit a pull request with a clear description

### 3. Documentation
Improvements to documentation are always welcome:
- Clarify methods
- Fix typos
- Add examples
- Improve code comments

## Code Style Guidelines

### R Code
- Use `tidyverse` style guide
- Use `<-` for assignment (not `=`)
- Use meaningful variable names
- Comment complex operations
- Use `here::here()` for file paths
- Avoid hard-coded paths

Example:
```r
# Good
cafi_data <- read_csv(here("data", "cafi", "mrb_fe_cafi_summer_2021_v4_AP_updated_2024.csv"))

# Avoid
cafi_data = read.csv("/Users/yourname/path/to/file.csv")
```

### Script Organization
Each analysis script should:
1. Start with a header comment block
2. Load required packages
3. Define functions
4. Load data
5. Perform analysis
6. Save outputs
7. Clean up workspace

## Reproducibility

All contributions must maintain reproducibility:
- Use `set.seed()` for random operations
- Document R version and package versions
- Use relative paths (via `here` package)
- Avoid platform-specific code
- Test on multiple systems if possible

## Testing Changes

Before submitting:
1. Run the modified script to ensure it works
2. Check that outputs match expected results
3. Verify no new warnings or errors
4. Test with a clean R session (`Restart R`)

## Pull Request Process

1. Update documentation to reflect changes
2. Add your name to contributors if appropriate
3. Ensure the PR description clearly describes changes
4. Link to relevant issues
5. Request review from maintainers

## Questions?

Contact Adrian Stier at astier@ucsb.edu

## Code of Conduct

This project follows the [Contributor Covenant](https://www.contributor-covenant.org/) Code of Conduct. By participating, you are expected to uphold this code.

Thank you for helping improve this project!
