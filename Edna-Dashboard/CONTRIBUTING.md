# Contributing

Thanks for your interest in the eDNA Biodiversity Dashboard.

1. Fork the repository and create a branch: `git checkout -b feature/short-name`.
2. Install dependencies: `pip install -r requirements.txt pytest`.
3. Keep backend logic in `src/` (no Streamlit imports) and page code in `views/`.
4. Run the checks before opening a pull request:
   ```bash
   python -m pytest -q tests
   python tests/smoke_app.py
   ```
5. Open a pull request describing what changed and why.

Please remember that the bundled data is synthetic. Do not present demo output as real ecological findings.
