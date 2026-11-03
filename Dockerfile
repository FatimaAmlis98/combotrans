FROM python:3.12-slim
ENV PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1 COMBOTRANS_HOME=/app
WORKDIR /app
COPY pyproject.toml README.md LICENSE ./
COPY src ./src
RUN pip install --no-cache-dir ".[api,dashboard]"
COPY configs ./configs
COPY app ./app
COPY data/demo ./data/demo
COPY scripts ./scripts
RUN useradd --create-home combotrans && mkdir -p /app/data && chown -R combotrans /app/data
USER combotrans
EXPOSE 8000 8501
CMD ["uvicorn", "combotrans.api.main:app", "--host", "0.0.0.0", "--port", "8000"]
