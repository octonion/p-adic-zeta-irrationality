.PHONY: verify
verify:
	sha256sum -c hybrid_rational_interval_certificate_sha256.txt
	@set -eu; t=$$(mktemp); trap 'rm -f "$$t"' EXIT; \
	python3 -I hybrid_rational_interval_certificate.py > "$$t"; \
	cmp "$$t" hybrid_rational_interval_certificate_output.txt
	python3 -I scalar_checks.py
