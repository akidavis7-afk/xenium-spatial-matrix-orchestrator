FROM python:3.12-slim

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    MPLBACKEND=Agg

WORKDIR /app

COPY requirements.txt pyproject.toml ./
RUN python -m pip install --upgrade pip \
    && python -m pip install --no-cache-dir -r requirements.txt

COPY . .

RUN python scripts/generate_demo_data.py \
    && python -m pytest -q

CMD ["python", "run.py", "run", "--input", "data/demo_cells_wide.csv", "--config", "configs/demo.yaml", "--output-dir", "results/demo"]
