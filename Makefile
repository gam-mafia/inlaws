.PHONY: test test-secondary test-full

TEST_CPUS ?= 4
export TEST_CPUS

test:
	Rscript --vanilla tools/run-tests.R primary

test-secondary:
	Rscript --vanilla tools/run-tests.R secondary

test-full:
	Rscript --vanilla tools/run-tests.R full
