@echo off
REM Windows launcher: installs requirements once, then starts the dashboard on http://localhost:8501
python -m pip install -r requirements.txt
python -m streamlit run app.py
