# nci-webtools-dceg-mSigPortal
Mutational Signature Portal Analysis Tool

### Getting Started

#### Install Dependencies
```bash
cd client
npm install
cd ../server
npm install
```

#### Create Configuration File
```bash
cd server
cp config.example.json config.json
# Update config.json with properties specific to your environment
```

#### Start Server
```bash
npm start
# Server runs on port 8330 by default
```

#### Start Client
```bash
cd client
npm start
# Client runs on port 3000 by default
```

### Server tests

From the repository root, run the Node API tests with `npm --prefix server test`.
For Docker-based suites, see the [R backend and refitting tests](server/tests/regression/R-README.md)
and the [Python profiler and extraction tests](server/tests/regression/README.md).
