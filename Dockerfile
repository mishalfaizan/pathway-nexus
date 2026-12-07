FROM node:22-bookworm-slim AS ui
WORKDIR /ui
COPY frontend/ ./
RUN npm install --no-audit --no-fund && npm run build
FROM python:3.12-slim
WORKDIR /app
COPY backend/requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt && useradd -m nexus
COPY backend/app ./app
COPY --from=ui /ui/dist ./static
USER nexus
CMD ["sh","-c","uvicorn app.main:app --host 0.0.0.0 --port ${PORT:-8000}"]
